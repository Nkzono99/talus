#include "talus/particles.hpp"
#include "talus/weight_sum.hpp"
#include <algorithm>

namespace ps {
OpenPlane open_plane(const Mesh &mesh, int tag, const std::string &purpose) {
  // Choose one stable face, not an MPI-order-dependent average normal.
  std::uint64_t first = std::numeric_limits<std::uint64_t>::max();
  for (const auto &c : mesh.cells) if (c.material == 1)
    for (int f = 0; f < 4; ++f) if (c.boundary[f] == tag)
      first = std::min(first, 4 * static_cast<std::uint64_t>(c.id) + f);
  auto all = first;
  MPI_Allreduce(&first, &all, 1, MPI_UINT64_T, MPI_MIN, mesh.comm);
  require(all != std::numeric_limits<std::uint64_t>::max(), purpose + " tag is absent");
  int owner = first == all ? mesh.rank : mesh.size;
  MPI_Allreduce(MPI_IN_PLACE, &owner, 1, MPI_INT, MPI_MIN, mesh.comm);
  OpenPlane plane;
  for (const auto &c : mesh.cells) if (static_cast<std::uint64_t>(c.id) == all / 4) {
    const int f = all % 4;
    plane.point = c.x[(f + 1) % 4];
    plane.outward = c.outward(f);
  }
  MPI_Bcast(plane.point.data(), 3, MPI_DOUBLE, owner, mesh.comm);
  MPI_Bcast(plane.outward.data(), 3, MPI_DOUBLE, owner, mesh.comm);
  const double tolerance = 1e-10 * norm(mesh.upper - mesh.lower);
  int invalid = 0;
  for (const auto &c : mesh.cells)
    for (int f = 0; f < 4; ++f) if (c.boundary[f] == tag) {
      if (c.material != 1 || c.neighbor_rank[f] >= 0 ||
          norm(c.outward(f) - plane.outward) > 1e-10) invalid = 1;
      for (int i = 0; i < 4; ++i) if (i != f &&
          std::abs(dot(c.x[i] - plane.point, plane.outward)) > tolerance) invalid = 1;
    }
  MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, mesh.comm);
  require(!invalid, purpose + " requires a planar exterior plasma boundary tag");
  return plane;
}
void ParticleSet::configure_reservoirs() {
  reservoir_layers.clear();
  reservoir_feedback.clear();
  for (const auto &entry : physics.reservoirs) {
    const int tag = entry.first;
    const auto &r = entry.second;
    if (!r.density_matched) continue;
    const auto plane = open_plane(mesh, tag, "Density-matched reservoir");
    ReservoirLayer layer;
    layer.point = plane.point;
    layer.outward = plane.outward;
    layer.offset = r.layer_offset;
    layer.width = r.layer_width;
    long double volume = 0;
    WeightSum exact_volume;
    for (const auto &c : mesh.cells)
      if (layer.contains(c)) {
        volume += c.volume;
        if (physics.weights.mode != "none") exact_volume.add(c.volume);
      }
    MPI_Allreduce(MPI_IN_PLACE, &volume, 1, MPI_LONG_DOUBLE, MPI_SUM, mesh.comm);
    layer.volume = physics.weights.mode == "none" ? static_cast<double>(volume) : exact_volume.global(mesh.comm);
    require(is_finite(layer.volume) && layer.volume > 0,
            "Density-matched reservoir layer contains no plasma cell centers");
    reservoir_layers.emplace(tag, layer);
    for (std::size_t si = 0; si < physics.species.size(); ++si) {
      const auto s = physics.species[si].inflow();
      if (std::find(s.inflow_tags.begin(), s.inflow_tags.end(), tag) == s.inflow_tags.end()) continue;
      require(incoming_flux(s, -1. * layer.outward) > 0,
              "Density-matched reservoir requires nonzero incoming flux");
      reservoir_feedback.emplace(std::make_pair(tag, static_cast<int>(si)), ReservoirFeedback{});
    }
  }
}

void ParticleSet::update_reservoirs(double dt) {
  const auto ns = physics.species.size();
  for (const auto &entry : reservoir_layers) {
    const int tag = entry.first;
    const auto &r = physics.reservoirs.at(tag);
    require(dt <= .1 * r.tau, "Density-matched reservoir requires tau >= 10*dt");
    const auto &layer = entry.second;
    std::vector<unsigned char> selected(mesh.cells.size());
    for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) selected[ci] = layer.contains(mesh.cells[ci]);
    std::vector<std::uint64_t> counts(ns);
    std::vector<long double> unequal_weight(ns);
    const bool controlled_weights=physics.weights.mode!="none";
    std::vector<WeightSum> exact(ns);
    for (std::size_t i = 0; i < particles.size(); ++i) if (selected[particles.cell(i)]) {
      const int si = particles.species(i);
      const double weight = particles.weight[i];
      if(controlled_weights) { exact[si].add(weight); continue; }
      // Equal-weight runs reduce integer counts; legacy weights use extended precision.
      if (weight == physics.species[si].macro_weight) ++counts[si];
      else unequal_weight[si] += weight;
    }
    MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(ns), MPI_UINT64_T, MPI_SUM, mesh.comm);
    MPI_Allreduce(MPI_IN_PLACE, unequal_weight.data(), static_cast<int>(ns), MPI_LONG_DOUBLE, MPI_SUM, mesh.comm);
    for (std::size_t si = 0; si < ns; ++si) {
      const auto it = reservoir_feedback.find({tag, static_cast<int>(si)});
      if (it == reservoir_feedback.end()) continue;
      const auto &s = physics.species[si];
      auto &state = it->second;
      state.measured_density = (controlled_weights ? exact[si].global(mesh.comm) :
          static_cast<double>(counts[si] * static_cast<long double>(s.macro_weight) +
                              unequal_weight[si])) / layer.volume;
      const double target = s.inflow_target_density.value_or(s.inflow().density);
      const double limit = std::log(r.max_scale);
      // Integral control of log flux; clipping is also the anti-windup rule.
      state.log_scale = std::clamp(state.log_scale + dt / r.tau * (1 - state.measured_density / target),
                                   -limit, limit);
      require(is_finite(state.log_scale) && is_finite(state.measured_density),
              "Nonfinite density-matched reservoir state");
      ++state.updates;
    }
  }
}
} // namespace ps
