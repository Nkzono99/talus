#pragma once
#include "run_options.hpp"
#include "talus/log_files.hpp"
#include "talus/message_buffer.hpp"
#include "talus/phases.hpp"
#include <optional>

namespace ps {
// Wall time and events of the whole run. Seconds are the maximum over the ranks of each step; those of
// the steps are complete on rank 0 only.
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
// Sums over the ranks at the end of a step. All members are doubles, the counts too (exact below 2^53),
// so that one reduction adds them.
struct StepSums {
  double particles = 0, plasma_charge = 0, surface_charge = 0, electrode_charge = 0, external_charge = 0;
  double deposited_charge = 0; // of the right-hand side of the Poisson equation
  double kinetic_energy = 0, field_energy = 0, absorbed_energy = 0, external_energy = 0, emitted_energy = 0;
  double reflection_heat = 0, sliding_heat = 0, surface_hops = 0, surface_slides = 0;
  double weight_splits = 0, weight_children = 0, weight_merges = 0, weight_removed = 0;
  double weight_potential_change = 0, weight_kinetic_change = 0;
};
// Wall time of the parts of a step, the largest of all ranks. Doubles only, too.
struct StepSeconds {
  double solve = 0, drift = 0, advance = 0, sort = 0, weight_control = 0;
};
// What the logs tell about one step. Each rank fills in its shares and its times; StepReduction brings
// the sums and the maxima to rank 0. The rest is the same on every rank.
struct StepRecord {
  int step = 0;
  StepSums sums;
  std::vector<double> surface; // SurfaceObservables::add_sums
  StepSeconds seconds;
  double exterior_energy = 0; // of the field outside of the mesh
  int iterations = 0;
  double relative_residual = 0, neutralizing_charge = 0;
  std::map<int, double> floating_charge, floating_potential;
  std::map<std::pair<int, int>, ReservoirFeedback> reservoirs;
};
// Fills in what follows from the state after a step: the shares of this rank, and what every rank knows.
void measure(const Run &, StepRecord &);
// The reduction of one step ends while the next one is computed: no rank waits for the others to report. The ranks
// form groups. At the start every rank sends its shares to the first one of its group. That one adds them up in
// pass_on, which comes after a point where all ranks have met, and sends the sums to rank 0, which needs them in
// finish. A reduction of MPI would take its steps only while the ranks call MPI. Every rank calls every function.
class StepReduction {
public:
  explicit StepReduction(MPI_Comm);
  // An exception that leaves a reduction under way ends the run: do not wait for it, and leave it its memory.
  ~StepReduction() { if (record) buffers.release(); }
  StepReduction(const StepReduction &) = delete;
  StepReduction &operator=(const StepReduction &) = delete;
  void start(StepRecord); // after finish has returned the previous one
  void pass_on();         // before finish, which does it at the latest
  // The record of the last start; complete on rank 0. Empty if there is none.
  std::optional<StepRecord> finish();

private:
  struct Incoming { // from the ranks of the group, or from the first ranks of the other groups
    MessageBuffer<double> values;
    std::vector<MPI_Request> requests;
  };
  struct Buffers {
    MessageBuffer<double> values; // the sums, and behind them the maxima
    Incoming members, groups;
    std::vector<MPI_Request> sends;
  };
  MPI_Comm comm;
  int rank, size, group;
  bool passed_on = false;
  std::optional<StepRecord> record; // while its reduction is under way
  std::unique_ptr<Buffers> buffers = std::make_unique<Buffers>();
  void send(int destination);
  void expect(Incoming &, int end, int stride);
  void add(Incoming &);
};

// Resolution, noise and heating estimates with their warnings, as key=value lines. Collective.
std::string numerical_report(const Mesh &, const Physics &, double dt, double duration);
// Charge relaxation times of the dielectrics that conduct, as key=value lines.
std::string conduction_report(const Field &);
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
  void step(const StepRecord &, double charge_defect); // diagnostics, reservoirs and surface
  void phases(int step); // mean seconds per step since the last call
  void commit() { files.commit(); }
  void drain() { files.drain(); }

private:
  std::ostream *open(const char *name, int digits = 17);
  const Run &run;
  const bool root;
  LogFiles files;
  std::ostream none{nullptr};
  std::ostream *diagnostics_log = &none, *balance_log = &none, *surface_log = &none, *reservoir_log = &none,
               *phase_log = &none, *sheath_log = &none, *spectrum_log = &none;
  std::array<double, phase_count> phase_mark{};
};
} // namespace ps
