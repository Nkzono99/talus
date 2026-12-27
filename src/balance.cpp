#include "talus/balance.hpp"
#include "talus/distributed.hpp"
#include "talus/phases.hpp"
#include <algorithm>
#include <numeric>
#include <type_traits>

namespace ps {
namespace {
int owner(const std::vector<PetscInt> &cuts, PetscInt order) {
  require(order >= 0 && order < cuts.back(), "Invalid Morton cell index");
  return static_cast<int>(std::upper_bound(cuts.begin(), cuts.end(), order) - cuts.begin()) - 1;
}
std::uint64_t sum_count(std::uint64_t n, MPI_Comm comm) {
  std::uint64_t total;
  MPI_Allreduce(&n, &total, 1, MPI_UINT64_T, MPI_SUM, comm);
  return total;
}
// The load of every rank: work in any unit, and particles.
LoadStats collect_loads(const Mesh &mesh, double work, std::size_t particles) {
  const std::array<double, 2> mine{work, static_cast<double>(particles)};
  std::vector<std::array<double, 2>> loads(mesh.size);
  MPI_Allgather(mine.data(), 2, MPI_DOUBLE, loads.data(), 2, MPI_DOUBLE, mesh.comm);
  LoadStats stats;
  for (const auto &load : loads) {
    stats.total_work += load[0];
    stats.max_work = std::max(stats.max_work, load[0]);
    stats.total_particles += static_cast<std::uint64_t>(load[1]);
    stats.max_particles = std::max(stats.max_particles, static_cast<std::uint64_t>(load[1]));
  }
  if (stats.total_work > 0) stats.work_imbalance = stats.max_work * mesh.size / stats.total_work;
  if (stats.total_particles > 0)
    stats.particle_imbalance = static_cast<double>(stats.max_particles) * mesh.size / stats.total_particles;
  return stats;
}
double estimated_work(const Mesh &mesh, const ParticleSet &particles, const BalanceOptions &options) {
  const auto crossings = std::accumulate(particles.crossings.begin(), particles.crossings.end(), std::int64_t{0});
  return options.cell_weight * mesh.cells.size() +
         options.particle_weight * (particles.particles.size() + options.walk_weight * crossings);
}
// Where to cut the sequence of the cells into one piece for every rank, so that the busiest rank has
// the least work. Rank 0 holds the weights of all cells for a moment.
std::vector<PetscInt> weighted_cuts(const Mesh &mesh, const std::vector<double> &weights) {
  std::vector<int> counts(mesh.size), first(mesh.size);
  for (int r = 0; r < mesh.size; ++r) {
    first[r] = mpi_count(mesh.cell_offsets[r]);
    counts[r] = mpi_count(mesh.cell_offsets[r + 1] - mesh.cell_offsets[r]);
  }
  const auto cells = static_cast<std::size_t>(mesh.global_cells);
  std::vector<double> all(mesh.rank == 0 ? cells : 0);
  MPI_Gatherv(weights.data(), counts[mesh.rank], MPI_DOUBLE, all.data(), counts.data(), first.data(), MPI_DOUBLE, 0,
              mesh.comm);
  std::vector<PetscInt> cuts(mesh.size + 1, 0);
  cuts.back() = mesh.global_cells;
  if (mesh.rank == 0) {
    const double heaviest = *std::max_element(all.begin(), all.end());
    std::partial_sum(all.begin(), all.end(), all.begin()); // the work up to the end of each cell
    // Gives one rank after the other all that it can take below the limit, but every rank a cell.
    const auto fill = [&](double limit) {
      double before = 0;
      for (int r = 1; r < mesh.size; ++r) {
        const auto end = std::upper_bound(all.begin() + cuts[r - 1], all.end(), before + limit) - all.begin();
        cuts[r] = std::clamp<PetscInt>(end, cuts[r - 1] + 1, mesh.global_cells - mesh.size + r);
        before = all[cuts[r] - 1];
      }
      return all.back() - before <= limit; // the last one takes the rest
    };
    const double mean = all.back() / mesh.size;
    double low = std::max(mean, heaviest), high = mean + heaviest;
    while (high - low > 1e-3 * mean) {
      const double limit = .5 * (low + high);
      (fill(limit) ? high : low) = limit;
    }
    fill(high);
  }
  MPI_Bcast(cuts.data(), mpi_count(cuts.size()), MPIU_INT, 0, mesh.comm);
  return cuts;
}
struct CellPacket {
  Cell cell;
  CellSurface surface;
  std::uint64_t birth_counter;
  std::array<double, 4> plasma_load;
  int crossings = 0;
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
  const auto stats = collect_loads(mesh, estimated_work(mesh, particles, options), particles.particles.size());
  require(is_finite(stats.total_work) && stats.total_work > 0, "Nonfinite balance cost");
  return stats;
}
BalanceResult LoadBalancer::check(Mesh &mesh, ParticleSet &particles, Field &field) {
  if (!options.measured) return rebalance(mesh, particles, field, options);
  const PhaseScope scope(Phase::balance);
  const double start = MPI_Wtime(), total = phase_clock().work(), seconds = total - worked;
  worked = total;
  BalanceResult result;
  result.before = result.after = collect_loads(mesh, seconds, particles.particles.size());
  const double excess = result.before.work_imbalance - 1, loss = excess * result.before.total_work / mesh.size;
  if (tried_at > 0) { // the last attempt helped if it took away half of the excess
    patience = excess < .5 * tried_at ? std::max(1., patience / 2) : std::min(most_patience, 2 * patience);
    tried_at = 0;
    left = left > 0 ? std::min(excess, 2 * left) : excess;
  }
  lost += loss;
  const bool uneven = result.before.work_imbalance >= options.threshold, fresh = excess > 2 * left;
  const auto due = [&](double sum) { return uneven && sum > (fresh ? 1 : patience) * price; };
  if (timing && due(lost)) {
    result = rebalance(mesh, particles, field, options, false, seconds);
    price = result.seconds;
    tried_at = excess;
    lost = 0;
  } else
    result.seconds = MPI_Wtime() - start;
  // Only the steps before a check that may move cells time each of them.
  timing = due(lost + loss);
  particles.cell_seconds.assign(timing ? mesh.cells.size() : 0, 0.);
  return result;
}

std::uint64_t hand_over(ParticleStore &particles, const Mesh &mesh, const std::vector<PetscInt> &cuts, std::size_t part) {
  const auto first = mesh.cell_offsets[mesh.rank];
  std::vector<int> owners;
  for (const auto &cell : mesh.cells) owners.push_back(owner(cuts, cell.order));
  const auto count = particles.size();
  // Those that stay keep their places in the store, and those that arrive take the places of those that left.
  std::vector<std::size_t> left;
  std::size_t next = 0, filled = 0;
  int more = 1;
  while (more) {
    std::vector<std::vector<Particle>> leaving(mesh.size);
    for (const auto most = left.size() + part; next < count && left.size() < most; ++next) {
      const int cell = particles.cell(next), to = owners.at(cell);
      const auto there = static_cast<int>(first + cell - cuts[to]);
      if (to == mesh.rank) particles.tag[next] = ParticleStore::with_cell(particles.tag[next], there);
      else {
        leaving[to].push_back(particles[next]);
        leaving[to].back().cell = there;
        left.push_back(next);
      }
    }
    for (const auto &p : exchange_records(std::move(leaving), mesh.comm))
      if (filled < left.size()) particles.set(left[filled++], p);
      else particles.push_back(p);
    more = next < count;
    MPI_Allreduce(MPI_IN_PLACE, &more, 1, MPI_INT, MPI_MAX, mesh.comm);
  }
  if (filled < left.size()) { // more left than arrived
    std::vector<std::array<std::size_t, 2>> kept;
    std::size_t begin = 0;
    for (; filled < left.size(); begin = left[filled++] + 1) {
      particles.release(particles.tag[left[filled]]);
      kept.push_back({begin, left[filled]});
    }
    kept.push_back({begin, particles.size()});
    particles.keep(kept);
  }
  return left.size();
}
BalanceResult rebalance(Mesh &mesh, ParticleSet &particles, Field &field,
                        const BalanceOptions &options, bool initial, double seconds) {
  const PhaseScope scope(Phase::balance);
  options.validate();
  require(&particles.mesh == &mesh && &field.mesh == &mesh, "Mismatched mesh in rebalance");
  BalanceResult result;
  const double start = MPI_Wtime();
  const double estimate = estimated_work(mesh, particles, options), work = seconds > 0 ? seconds : estimate;
  result.before = result.after = collect_loads(mesh, work, particles.particles.size());
  require(is_finite(result.before.total_work) && result.before.total_work > 0, "Nonfinite balance cost");
  const auto finish = [&]() {
    result.seconds = global_max(MPI_Wtime() - start, mesh.comm);
    return result;
  };
  if (mesh.size == 1 || (!initial && result.before.work_imbalance < options.threshold))
    return finish();
  require(mesh.cells.size() == static_cast<std::size_t>(mesh.cell_offsets[mesh.rank + 1] -
                                                        mesh.cell_offsets[mesh.rank]),
          "Invalid local Morton interval");
  // What each cell is known to have taken, and the rest of the work of this rank as the estimate spreads it.
  auto weights = seconds > 0 ? particles.cell_seconds : std::vector<double>();
  const double rate = std::max(0., work - std::accumulate(weights.begin(), weights.end(), 0.)) / estimate;
  weights.resize(mesh.cells.size());
  for (auto &w : weights) w += rate * options.cell_weight;
  for (std::size_t i = 0; i < particles.particles.size(); ++i)
    weights.at(particles.particles.cell(i)) += rate * options.particle_weight;
  for (std::size_t i = 0; i < particles.crossings.size(); ++i)
    weights.at(i) += rate * options.particle_weight * options.walk_weight * particles.crossings[i];
  const auto cuts = weighted_cuts(mesh, weights);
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

  result.moved_particles = hand_over(particles.particles, mesh, cuts);
  particles.crossings.resize(mesh.cells.size());
  std::vector<std::vector<CellPacket>> outgoing_cells(mesh.size);
  std::vector<CellPacket> retained_cells;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i) {
    const int destination = owner(cuts, mesh.cells[i].order);
    CellPacket packet{mesh.cells[i], particles.surface.at(i), particles.birth_counter.at(i),
                      field.plasma_load.at(i), particles.crossings.at(i),
                      particles.weight_selected.empty() ?
                          static_cast<unsigned char>(0) : particles.weight_selected.at(i)};
    if (destination == mesh.rank)
      retained_cells.push_back(packet);
    else {
      outgoing_cells[destination].push_back(packet);
      ++result.moved_cells;
    }
  }
  auto received_cells = exchange_records(std::move(outgoing_cells), mesh.comm);
  retained_cells.insert(retained_cells.end(), received_cells.begin(), received_cells.end());
  std::sort(retained_cells.begin(), retained_cells.end(),
            [](const auto &a, const auto &b) { return a.cell.order < b.cell.order; });
  require(retained_cells.size() == static_cast<std::size_t>(cuts[mesh.rank + 1] - cuts[mesh.rank]),
          "Lost or duplicated cells in rebalance");
  particles.averages.redistribute(mesh, particles.observables, cuts);
  mesh.cells.resize(retained_cells.size());
  particles.surface.resize(retained_cells.size());
  particles.birth_counter.resize(retained_cells.size());
  particles.crossings.resize(retained_cells.size());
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
    particles.crossings[i] = packet.crossings;
    if (!particles.weight_selected.empty()) particles.weight_selected[i] = packet.weight_selected;
    field.plasma_load[i] = packet.plasma_load;
  }
  mesh.cell_offsets = cuts;
  mesh.refresh_local_nodes();
  field.refresh_mesh();
  particles.refresh_mesh();
  result.changed = true;
  result.moved_cells = sum_count(result.moved_cells, mesh.comm);
  result.moved_particles = sum_count(result.moved_particles, mesh.comm);
  result.after = collect_loads(mesh, predicted[mesh.rank], particles.particles.size());
  return finish();
}
} // namespace ps
