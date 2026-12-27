#pragma once
#include <array>
#include <mpi.h>

namespace ps {
// Exclusive wall time of the timestep phases on this rank. Scopes are opened on
// the initial thread only; a nested scope suspends the enclosing one. Waiting in
// a collective belongs to the phase that calls it, so a phase whose maximum over
// ranks is far above its mean marks imbalance rather than work.
#define TALUS_PHASES(X) \
  X(sources) X(trace) X(route) X(exchange) X(sort) X(weights) X(index) X(accumulate) \
  X(assemble) X(poisson) X(gather) X(kick) X(sample) X(balance) X(diagnostics) X(output) X(other)
enum class Phase {
#define TALUS_PHASE(name) name,
  TALUS_PHASES(TALUS_PHASE)
#undef TALUS_PHASE
  count
};
constexpr int phase_count = static_cast<int>(Phase::count);
inline const char *phase_name(int i) {
  static const char *const names[] = {
#define TALUS_PHASE(name) #name,
      TALUS_PHASES(TALUS_PHASE)
#undef TALUS_PHASE
  };
  return names[i];
}
struct PhaseClock {
  std::array<double, phase_count> seconds{};
  Phase current = Phase::other;
  double since = 0;
  bool running = false;
  void start() {
    seconds.fill(0);
    current = Phase::other;
    since = MPI_Wtime();
    running = true;
  }
  Phase enter(Phase next) {
    const Phase previous = current;
    if (running) {
      const double now = MPI_Wtime();
      seconds[static_cast<int>(current)] += now - since;
      since = now;
    }
    current = next;
    return previous;
  }
  void stop() {
    enter(current);
    running = false;
  }
  // Seconds in the phases in which a rank does not wait for others.
  double work() const {
    double sum = 0;
    for (const Phase phase : {Phase::sources, Phase::trace, Phase::route, Phase::sort, Phase::weights, Phase::index,
                              Phase::accumulate, Phase::gather, Phase::kick, Phase::sample, Phase::diagnostics})
      sum += seconds[static_cast<int>(phase)];
    return sum;
  }
};
inline PhaseClock &phase_clock() {
  static PhaseClock clock;
  return clock;
}
struct PhaseScope {
  Phase previous;
  explicit PhaseScope(Phase phase) : previous(phase_clock().enter(phase)) {}
  ~PhaseScope() { phase_clock().enter(previous); }
  PhaseScope(const PhaseScope &) = delete;
  PhaseScope &operator=(const PhaseScope &) = delete;
};
} // namespace ps
