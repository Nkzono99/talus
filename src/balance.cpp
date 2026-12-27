#include "talus/balance.hpp"
#include "talus/distributed.hpp"
#include "talus/phases.hpp"
#include <algorithm>
#include <numeric>
#include <type_traits>

namespace ps {
namespace {
double particle_work(const Particle &p, const BalanceOptions &options) {
  return options.particle_weight * (1 + options.walk_weight * std::max(0, p.crossings - 1));
}
int owner(const std::vector<PetscInt> &cuts, PetscInt order) {
  require(order >= 0 && order < cuts.back(), "Invalid Morton cell index");
  return static_cast<int>(std::upper_bound(cuts.begin(), cuts.end(), order) - cuts.begin()) - 1;
}
std::uint64_t sum_count(std::uint64_t n, MPI_Comm comm) {
  std::uint64_t total;
  MPI_Allreduce(&n, &total, 1, MPI_UINT64_T, MPI_SUM, comm);
  return total;
}
std::vector<PetscInt> weighted_cuts(const Mesh &mesh, const std::vector<double> &weights,
                                    double total) {
  std::vector<double> prefix(weights.size() + 1, 0);
  std::partial_sum(weights.begin(), weights.end(), prefix.begin() + 1);
  double offset = 0, local = prefix.back();
  MPI_Exscan(&local, &offset, 1, MPI_DOUBLE, MPI_SUM, mesh.comm);
  if (mesh.rank == 0)
    offset = 0;
  const auto begin = mesh.cell_offsets[mesh.rank];
  // Each rank proposes its nearest boundary. MINLOC makes ties deterministic.
  struct Candidate {
    double distance;
    int index;
  };
  std::vector<Candidate> candidates(mesh.size - 1), best(mesh.size - 1);
  for (int r = 1; r < mesh.size; ++r) {
    auto &candidate = candidates[r - 1];
    candidate = {std::numeric_limits<double>::infinity(), std::numeric_limits<int>::max()};
    const PetscInt low = std::max<PetscInt>(0, r - begin);
    const PetscInt high =
        std::min<PetscInt>(weights.size(), mesh.global_cells - mesh.size + r - begin);
    if (low > high)
      continue;
    const double target = total * r / mesh.size;
    const auto found = static_cast<PetscInt>(
        std::lower_bound(prefix.begin(), prefix.end(), target - offset) - prefix.begin());
    for (PetscInt k : {std::clamp(found, low, high), std::clamp(found - 1, low, high)}) {
      const double distance = std::abs(offset + prefix[k] - target);
      const int index = static_cast<int>(begin + k);
      if (distance < candidate.distance ||
          (distance == candidate.distance && index < candidate.index))
        candidate = {distance, index};
    }
  }
  MPI_Allreduce(candidates.data(), best.data(), mesh.size - 1, MPI_DOUBLE_INT, MPI_MINLOC,
                mesh.comm);
  std::vector<PetscInt> cuts(mesh.size + 1, 0);
  cuts.back() = mesh.global_cells;
  for (int r = 1; r < mesh.size; ++r)
    cuts[r] =
        std::clamp<PetscInt>(best[r - 1].index, cuts[r - 1] + 1, mesh.global_cells - mesh.size + r);
  return cuts;
}
struct CellPacket {
  Cell cell;
  CellSurface surface;
  std::uint64_t birth_counter;
  std::array<double, 4> plasma_load;
  unsigned char weight_selected = 0;
};
} // namespace

void BalanceOptions::validate() const {
  require(every >= 0, "balance_every must be nonnegative");
  require(is_finite(cell_weight) && cell_weight > 0 && is_finite(particle_weight) &&
              particle_weight >= 0,
          "Balance weights require cell > 0 and particle >= 0");
  require(is_finite(walk_weight) && walk_weight >= 0,
          "balance_walk_weight must be finite and nonnegative");
  require(is_finite(threshold) && threshold >= 1 && is_finite(min_improvement) &&
              min_improvement >= 0 && min_improvement < 1,
          "Balance threshold must be >= 1; min_improvement must be in [0,1)");
}
LoadStats load_stats(const Mesh &mesh, const ParticleSet &particles,
                     const BalanceOptions &options) {
  LoadStats stats;
  const std::uint64_t n = particles.particles.size();
  stats.total_particles = sum_count(n, mesh.comm);
  MPI_Allreduce(&n, &stats.max_particles, 1, MPI_UINT64_T, MPI_MAX, mesh.comm);
  double work = options.cell_weight * mesh.cells.size();
  for (const auto &p : particles.particles) work += particle_work(p, options);
  stats.total_work = global_sum(work, mesh.comm);
  stats.max_work = global_max(work, mesh.comm);
  require(is_finite(stats.total_work) && stats.total_work > 0, "Nonfinite balance cost");
  stats.work_imbalance = stats.max_work * mesh.size / stats.total_work;
  if (stats.total_particles > 0)
    stats.particle_imbalance =
        static_cast<double>(stats.max_particles) * mesh.size / stats.total_particles;
  return stats;
}

BalanceResult rebalance(Mesh &mesh, ParticleSet &particles, Field &field,
                        const BalanceOptions &options, bool initial) {
  const PhaseScope scope(Phase::balance);
  options.validate();
  require(&particles.mesh == &mesh && &field.mesh == &mesh, "Mismatched mesh in rebalance");
  BalanceResult result;
  const double start = MPI_Wtime();
  result.before = result.after = load_stats(mesh, particles, options);
  const auto finish = [&]() {
    result.seconds = global_max(MPI_Wtime() - start, mesh.comm);
    return result;
  };
  if (mesh.size == 1 || (!initial && result.before.work_imbalance < options.threshold))
    return finish();
  require(mesh.cells.size() == static_cast<std::size_t>(mesh.cell_offsets[mesh.rank + 1] -
                                                        mesh.cell_offsets[mesh.rank]),
          "Invalid local Morton interval");
  std::vector<double> weights(mesh.cells.size(), options.cell_weight);
  for (const auto &p : particles.particles) {
    require(p.remaining == 0, "Cannot rebalance during a particle drift");
    weights.at(p.cell) += particle_work(p, options);
  }
  const auto cuts = weighted_cuts(mesh, weights, result.before.total_work);
  if (cuts == mesh.cell_offsets)
    return finish();
  std::vector<double> local(mesh.size, 0), predicted(mesh.size);
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    local[owner(cuts, mesh.cells[i].order)] += weights[i];
  MPI_Allreduce(local.data(), predicted.data(), mesh.size, MPI_DOUBLE, MPI_SUM, mesh.comm);
  const double peak = *std::max_element(predicted.begin(), predicted.end());
  // Avoid expensive migration when an indivisible heavy cell prevents improvement.
  if (peak >= result.before.max_work * (1 - options.min_improvement))
    return finish();

  std::vector<std::vector<CellPacket>> outgoing_cells(mesh.size);
  std::vector<CellPacket> retained_cells;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i) {
    const int destination = owner(cuts, mesh.cells[i].order);
    CellPacket packet{mesh.cells[i], particles.surface.at(i), particles.birth_counter.at(i),
                      field.plasma_load.at(i), particles.weight_selected.empty() ?
                          static_cast<unsigned char>(0) : particles.weight_selected.at(i)};
    if (destination == mesh.rank)
      retained_cells.push_back(packet);
    else {
      outgoing_cells[destination].push_back(packet);
      ++result.moved_cells;
    }
  }
  std::vector<std::vector<Particle>> outgoing_particles(mesh.size);
  std::vector<Particle> retained_particles;
  for (auto p : particles.particles) {
    const auto order = mesh.cells.at(p.cell).order;
    const int destination = owner(cuts, order);
    p.cell = static_cast<int>(order - cuts[destination]);
    if (destination == mesh.rank)
      retained_particles.push_back(p);
    else {
      outgoing_particles[destination].push_back(p);
      ++result.moved_particles;
    }
  }
  auto received_cells = exchange_records(std::move(outgoing_cells), mesh.comm);
  retained_cells.insert(retained_cells.end(), received_cells.begin(), received_cells.end());
  std::sort(retained_cells.begin(), retained_cells.end(),
            [](const auto &a, const auto &b) { return a.cell.order < b.cell.order; });
  auto received_particles = exchange_records(std::move(outgoing_particles), mesh.comm);
  retained_particles.insert(retained_particles.end(), received_particles.begin(),
                            received_particles.end());
  require(retained_cells.size() == static_cast<std::size_t>(cuts[mesh.rank + 1] - cuts[mesh.rank]),
          "Lost or duplicated cells in rebalance");
  particles.averages.redistribute(mesh, particles.observables, cuts);
  mesh.cells.resize(retained_cells.size());
  particles.surface.resize(retained_cells.size());
  particles.birth_counter.resize(retained_cells.size());
  if (!particles.weight_selected.empty()) particles.weight_selected.resize(retained_cells.size());
  field.plasma_load.resize(retained_cells.size());
  particles.observables.redistribute(mesh, cuts);
  for (std::size_t i = 0; i < retained_cells.size(); ++i) {
    auto &packet = retained_cells[i];
    require(packet.cell.order == cuts[mesh.rank] + static_cast<PetscInt>(i),
            "Invalid Morton sequence after rebalance");
    for (int face = 0; face < 4; ++face) {
      const auto neighbor = packet.cell.neighbor_order[face];
      if (neighbor < 0)
        continue;
      const int destination = owner(cuts, neighbor);
      packet.cell.neighbor_rank[face] = destination;
      packet.cell.neighbor_cell[face] = static_cast<int>(neighbor - cuts[destination]);
    }
    mesh.cells[i] = packet.cell;
    particles.surface[i] = packet.surface;
    particles.birth_counter[i] = packet.birth_counter;
    if (!particles.weight_selected.empty()) particles.weight_selected[i] = packet.weight_selected;
    field.plasma_load[i] = packet.plasma_load;
  }
  mesh.cell_offsets = cuts;
  particles.particles = std::move(retained_particles);
  mesh.refresh_local_nodes();
  field.refresh_mesh();
  particles.refresh_mesh();
  result.changed = true;
  result.moved_cells = sum_count(result.moved_cells, mesh.comm);
  result.moved_particles = sum_count(result.moved_particles, mesh.comm);
  result.after = load_stats(mesh, particles, options);
  return finish();
}
} // namespace ps
