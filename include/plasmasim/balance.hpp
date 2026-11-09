#pragma once
#include "particles.hpp"

namespace ps {
struct BalanceOptions {
  bool initial = true;
  int every = 20;
  double cell_weight = 4, particle_weight = 1;
  // Previous drift's visited cells, including remote segments. Zero restores
  // the particle-count model; one charges each visit like the first visit.
  double walk_weight = 1;
  double threshold = 1.15, min_improvement = .05;
  void validate() const;
};
struct LoadStats {
  double work_imbalance = 1, particle_imbalance = 1;
  double max_work = 0, total_work = 0;
  std::uint64_t max_particles = 0, total_particles = 0;
};
struct BalanceResult {
  bool changed = false;
  LoadStats before, after;
  std::uint64_t moved_cells = 0, moved_particles = 0;
  double seconds = 0;
};
LoadStats load_stats(const Mesh &, const ParticleSet &, const BalanceOptions &);
// Collective; only call between completed timesteps, with no in-flight drift.
// Global field DOFs stay on their original ranks; cells/particles/surface loads move.
BalanceResult rebalance(Mesh &, ParticleSet &, Field &, const BalanceOptions &,
                        bool initial = false);
} // namespace ps
