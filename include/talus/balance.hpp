#pragma once
#include "particles.hpp"

namespace ps {
struct BalanceOptions {
  bool initial = true;
  int every = 20;
  // During a run the load of a rank is the time that it worked, and the cells move once the busiest rank
  // has cost more time than the last move took. Without this, the estimated work decides alone: the cells
  // are then on the same ranks in every run of a case.
  bool measured = true;
  // The estimated work of a cell, of a particle, and of each further cell that it crossed in the last step.
  double cell_weight = 4, particle_weight = 1, walk_weight = 2.5;
  double threshold = 1.05, min_improvement = .03;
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
// Collective; only call between two steps, with no flight under way. The closing kick may still be due.
// Global field DOFs stay on their original ranks; cells/particles/surface loads move.
// seconds: the time that this rank worked with its present cells, or zero on all ranks to go by the
// estimated work alone. What particles.cell_seconds does not hold of it spreads over the cells like the estimate.
BalanceResult rebalance(Mesh &, ParticleSet &, Field &, const BalanceOptions &,
                        bool initial = false, double seconds = 0);
// The part of it for the particles: each goes to the rank that gets its cell when the sequence of the cells of this
// mesh is cut there, and its cell has the number that it will have on that rank. A rank gives away at most `part`
// particles at a time, so that a move needs little more memory than the particles. Returns how many left this rank.
std::uint64_t hand_over(ParticleStore &, const Mesh &, const std::vector<PetscInt> &cuts, std::size_t part = 1 << 16);
// Decides during a run whether the cells move, as BalanceOptions say.
class LoadBalancer {
public:
  explicit LoadBalancer(const BalanceOptions &o) : options(o) {}
  BalanceResult check(Mesh &, ParticleSet &, Field &); // collective, like rebalance

private:
  static constexpr double most_patience = 64;
  const BalanceOptions options;
  double worked = 0; // phase_clock().work() at the last check
  bool timing = false; // the cells have been timed since then
  // The excess is what the busiest rank worked longer than the average one, as a share of the average.
  double lost = 0;     // seconds of excess since the last attempt to move cells
  double price = 0;    // seconds that this attempt took
  double tried_at = 0; // the excess that led to it, until the next check has judged it
  double left = 0;     // the excess at that check, but at most twice what it was after the attempt before
  // How many times the price must be lost before the next attempt: twice as many after one that did not
  // help. An excess that no move takes away then costs few moves. Once is enough while the excess is more
  // than twice what was left, as after something that held up some ranks for a while. An attempt made by the
  // times of such a while can leave more than it found. That does not count in full, so that the next one,
  // which repairs it, comes at once too.
  double patience = 1;
};
} // namespace ps
