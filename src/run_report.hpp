#pragma once
#include "run_options.hpp"
#include "talus/log_files.hpp"
#include "talus/phases.hpp"

namespace ps {
// Wall time and events of the whole run. Seconds are the maximum over the ranks of each step.
struct RunTotals {
  double mesh_seconds = 0, setup_seconds = 0;
  double solve = 0, drift = 0, balance = 0, advance = 0, sort = 0, weight_control = 0;
  std::uint64_t weight_control_steps = 0, exchange_rounds = 0;
  std::uint64_t rebalances = 0, moved_cells = 0, moved_particles = 0;
  BalanceResult initial_balance;
  void add(const BalanceResult &);
};
// The parts of a running simulation.
struct Run {
  const RunOptions &options;
  Mesh &mesh;
  Field &field;
  ParticleSet &particles;
  int mpi_thread_level;
  RunTotals totals;
  double time(int step) const { return step * options.state.dt; }
};
// One line of diagnostics.csv: global sums at the end of a step.
struct StepDiagnostics {
  std::uint64_t particles = 0;
  double plasma_charge = 0, surface_charge = 0, electrode_charge = 0, external_charge = 0;
  double charge_defect = 0, kinetic_energy = 0, field_energy = 0, absorbed_energy = 0;
  double external_energy = 0, emitted_energy = 0, reflection_heat = 0, sliding_heat = 0;
  std::array<std::uint64_t, 2> surface_events{}; // hops, slides
  std::array<std::uint64_t, 4> weight_events{};  // splits, children, merges, removed
  double weight_potential_change = 0, weight_kinetic_change = 0;
  double solve_seconds = 0, drift_seconds = 0;
};

// Resolution, noise and heating estimates with their warnings, as key=value lines. Collective.
std::string numerical_report(const Mesh &, const Physics &, double dt, double duration);
// Charge relaxation times of the dielectrics that conduct, as key=value lines.
std::string conduction_report(const Field &, double dt);
// run_config.txt, physics.opts and the resolved case. Rank 0 only.
void write_run_config(const Run &, const CaseArguments &, const std::string &resolution);
// summary.txt and the closing line on standard output. Collective.
void write_summary(const Run &);

// The CSV logs. Every rank calls every function; only rank 0 has files.
class RunLogs {
public:
  explicit RunLogs(const Run &);
  void balance(int step, const BalanceResult &);
  void sheath(int step);
  void diagnostics(int step, const StepDiagnostics &);
  void surface(int step);
  void phases(int step); // mean seconds per step since the last call
  void commit() { files.commit(); }
  void drain() { files.drain(); }

private:
  std::ostream *open(const char *name, int digits = 17);
  void reservoirs(int step);
  const Run &run;
  const bool root;
  LogFiles files;
  std::ostream none{nullptr};
  std::ostream *diagnostics_log = &none, *balance_log = &none, *surface_log = &none, *reservoir_log = &none,
               *phase_log = &none, *sheath_log = &none, *spectrum_log = &none;
  std::array<double, phase_count> phase_mark{};
};
} // namespace ps
