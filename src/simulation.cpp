#include "simulation.hpp"
#include "case_internal.hpp"
#include "run_report.hpp"
#include "talus/core_waker.hpp"
#include "talus/output.hpp"
#include <filesystem>
#include <iostream>

namespace ps {
namespace {
// The meshes that rank 0 reads or generates as a whole; empty on the other ranks and for the rest.
RawMesh root_mesh(const RunOptions &o, CaseConfig &config) {
  int rank = 0;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  if (rank != 0 || o.restarted() || !o.mesh_state.empty() || o.distributed_mesh) return {};
  auto raw = !o.mesh_file.empty() ? read_gmsh(o.mesh_file)
             : o.case_mesh        ? config.make_mesh()
                                  : make_slab(o.n, o.amplitude, o.grading, o.dielectric);
  config.mesh_sha256 = mesh_digest(raw);
  config.mesh_hash_kind = "raw-mesh-v1";
  if (o.state.field.free_space) mark_free_space_boundary(raw);
  if (!o.write_mesh.empty()) write_gmsh(raw, o.write_mesh);
  return raw;
}
// This rank's part of the mesh. raw is consumed.
Mesh load_mesh(const RunOptions &o, RawMesh raw, CaseConfig &config) {
  const bool free_space = o.state.field.free_space;
  auto mesh = o.restarted()           ? read_mesh_state(o.restart, PETSC_COMM_WORLD)
              : !o.mesh_state.empty() ? read_mesh_state(o.mesh_state, PETSC_COMM_WORLD)
              : o.distributed_mesh    ? distribute_slab(o.n, o.amplitude, o.grading, o.dielectric,
                                                        PETSC_COMM_WORLD, o.mesh, free_space)
                                      : distribute(std::move(raw), PETSC_COMM_WORLD, o.mesh);
  if (o.distributed_mesh) {
    config.mesh_sha256 = distributed_mesh_digest(mesh);
    config.mesh_hash_kind = "distributed-cells-v1";
  }
  if (!o.mesh_state.empty()) {
    require(!o.periodic_set || mesh.options.periodic == o.mesh.periodic,
            "-mesh_state keeps the saved periodic topology");
    if (free_space) mark_free_space_boundary(mesh);
  }
  if (o.halo_layers != mesh.halo_layers) {
    mesh.halo_layers = o.halo_layers;
    mesh.refresh_walk_cells();
  }
  return mesh;
}
// The charge of the species in the initial plasma, plus one: the scale of the balance checks.
double initial_charge_scale(const Mesh &mesh, const Physics &physics) {
  double density = 0, volume = 0;
  for (const auto &s : physics.species) density += std::abs(s.charge) * s.density;
  for (const auto &cell : mesh.cells)
    if (cell.material == 1) volume += cell.volume;
  return 1 + density * global_sum(volume, mesh.comm);
}
double plasma_frequency(const Physics &physics) {
  double square = 0;
  for (const auto &s : physics.species) square += s.charge * s.charge * s.density / s.mass;
  return std::sqrt(square);
}
void load_particles(const RunOptions &o, ParticleSet &particles, Field &field) {
  const auto &state = o.state;
  const double time = o.initial_step * state.dt;
  particles.observables.options = state.surface;
  if (o.restarted()) {
    particles.configure(o.physics);
    restore_state(o.restart, particles, field);
    particles.observables.override_options(state.surface, time);
    particles.averages.override_options(particles.mesh, particles.physics.species.size(), state.ema,
                                        o.initial_step, time);
  } else {
    particles.initialize(o.physics);
    if (particles.sheath) particles.sheath->start();
    particles.averages.reset(particles.mesh, particles.physics.species.size(), state.ema);
  }
}
// The partition and the field that the first step starts from.
void prepare_first_step(Run &run) {
  const auto &options = run.options;
  auto &mesh = run.mesh;
  auto &field = run.field;
  auto &particles = run.particles;
  auto &balance = run.totals.initial_balance;
  // A resumed run keeps its saved partition: with the same number of ranks, every
  // rank goes on with its cells, and a single rank to the same bits.
  if (options.balance.initial && (!options.restarted() || mesh.resized_partition))
    balance = rebalance(mesh, particles, field, options.balance, true);
  else
    balance.before = balance.after = load_stats(mesh, particles, options.balance);
  run.totals.add(balance);
  particles.deposit(field);
  if (particles.sheath) field.set_plane_potential(particles.sheath->potential());
  // Preserve the checkpoint field exactly. Re-solving here perturbs the
  // warm-start trajectory and prevents bit-identical same-rank continuation.
  if (!options.restarted()) field.solve();
}
void announce(const Run &run, const std::string &resolution) {
  const auto &mesh = run.mesh;
  if (const auto &sheath = run.particles.sheath)
    std::cout << "outer sheath: plane at height " << sheath->height() << ", potential " << sheath->potential() << '\n';
  std::cout << "mesh: " << mesh.global_cells << " cells, " << mesh.global_nodes << " nodes, " << mesh.size
            << " ranks; h_min=" << mesh.hmin << '\n'
            << "mesh_seconds=" << run.totals.mesh_seconds << " setup_seconds=" << run.totals.setup_seconds << '\n'
            << resolution;
  if (run.options.state.dt * plasma_frequency(run.options.physics) > .2)
    std::cout << "Numerical resolution note: dt * omega_p > 0.2; run a timestep convergence study.\n";
}
// One time step: move and exchange the particles, solve the field, and sample the averages.
// Fills in what the step itself measures.
void advance(Run &run, LoadBalancer &balancer, RunLogs &logs, int step, StepRecord &now) {
  const auto &options = run.options;
  auto &mesh = run.mesh;
  auto &field = run.field;
  auto &particles = run.particles;
  auto &totals = run.totals;
  const double dt = options.state.dt, time = run.time(step);
  const auto seconds_since = [](double start) { return MPI_Wtime() - start; };
  const double step_start = MPI_Wtime();
  const bool ema_update = particles.averages.due(step, time);
  particles.advance_and_deposit(field, dt, static_cast<std::uint64_t>(step),
                                ema_update ? &particles.averages.deposition : nullptr);
  if (options.physics.weights.due(static_cast<std::uint64_t>(step))) {
    now.seconds.weight_control = particles.weight_control_seconds;
    ++totals.weight_control_steps;
  }
  if (options.particle_sort_every > 0 && step % options.particle_sort_every == 0) {
    const double sort_start = MPI_Wtime();
    particles.sort_by_cell();
    now.seconds.sort = seconds_since(sort_start);
  }
  now.seconds.drift = seconds_since(step_start);
  const double solve_start = MPI_Wtime();
  field.solve();
  particles.conduct(field);
  now.seconds.solve = seconds_since(solve_start);
  const auto finished = particles.finish_step_share(field);
  now.sums.plasma_charge = finished[0];
  now.sums.kinetic_energy = finished[1];
  if (particles.sheath && particles.sheath->end_step(field, step, dt)) logs.sheath(step);
  {
    const PhaseScope scope(Phase::sample);
    particles.observables.sample(field, particles, time, dt);
    particles.averages.sample(field, particles, step, dt);
  }
  if (options.balance.every > 0 && step % options.balance.every == 0 && step < options.steps) {
    const auto result = balancer.check(mesh, particles, field);
    totals.balance += result.seconds;
    totals.add(result);
    logs.balance(step, result);
  }
  now.seconds.advance = seconds_since(step_start);
}
// Fills in the other quantities of the logs: the shares of this rank, and what every rank knows.
void measure(const Run &run, StepRecord &now) {
  const auto &p = run.particles;
  const auto &field = run.field;
  auto &sums = now.sums;
  sums.particles = static_cast<double>(p.particles.size());
  sums.surface_charge = p.surface_charge_share();
  sums.electrode_charge = p.electrode_charge;
  sums.external_charge = p.external_charge;
  sums.deposited_charge = field.load_share();
  sums.field_energy = field.energy_share();
  sums.absorbed_energy = p.absorbed_energy;
  sums.external_energy = p.external_energy;
  sums.emitted_energy = p.emitted_energy;
  sums.reflection_heat = p.reflection_heat;
  sums.sliding_heat = p.sliding_heat;
  sums.surface_hops = static_cast<double>(p.surface_hops);
  sums.surface_slides = static_cast<double>(p.surface_slides);
  sums.weight_splits = static_cast<double>(p.weight_splits);
  sums.weight_children = static_cast<double>(p.weight_children);
  sums.weight_merges = static_cast<double>(p.weight_merges);
  sums.weight_removed = static_cast<double>(p.weight_removed);
  sums.weight_potential_change = p.weight_potential_change;
  sums.weight_kinetic_change = p.weight_kinetic_change;
  now.surface.assign(p.observables.sum_count(), 0);
  p.observables.add_sums(now.surface.data());
  now.exterior_energy = field.exterior_energy();
  now.iterations = field.iterations;
  now.relative_residual = field.relative_residual;
  now.neutralizing_charge = field.neutralizing_charge;
  now.floating_charge = field.floating_charge;
  now.floating_potential = field.floating_potential;
  now.reservoirs = p.reservoir_feedback;
}
// Rank 0 has the sums of a step: it writes the lines of the logs, and stops the run where the
// charge that left the plasma does not arrive on a surface, an electrode or outside the box.
void report(Run &run, RunLogs &logs, const StepRecord &record, double charge_scale) {
  if (run.mesh.rank != 0) return;
  const auto &sums = record.sums;
  const double plasma = sums.plasma_charge, surface = sums.surface_charge, electrode = sums.electrode_charge,
               external = sums.external_charge, initial = run.options.state.initial_charge;
  const double defect = plasma + surface + electrode - external - initial;
  const double scale = charge_scale + std::abs(plasma) + std::abs(surface) + std::abs(electrode) +
                       std::abs(external) + std::abs(initial);
  require(std::abs(defect) < 1e-10 * scale, "Particle/surface/electrode charge balance failed");
  require(std::abs(sums.deposited_charge - plasma - surface) < 1e-10 * scale, "Deposited charge mismatch");
  auto &totals = run.totals;
  totals.solve += record.seconds.solve;
  totals.drift += record.seconds.drift;
  totals.advance += record.seconds.advance;
  totals.sort += record.seconds.sort;
  totals.weight_control += record.seconds.weight_control;
  logs.step(record, defect);
}
bool every(int interval, int step) { return interval > 0 && step % interval == 0; }
bool snapshot_due(const RunOptions &o, int step) { return step == o.steps || every(o.output_every, step); }
bool checkpoint_due(const RunOptions &o, int step) { return step > o.initial_step && every(o.checkpoint_every, step); }
void write_step_output(const Run &run, RunState &state, int step) {
  const auto &o = run.options;
  const bool snapshot = snapshot_due(o, step), checkpoint = checkpoint_due(o, step);
  if (snapshot && o.writes("vtk")) write_output(run.mesh, run.field, run.particles, o.output, step);
  if ((snapshot && o.writes("hdf5")) || checkpoint) {
    state.step = step;
    write_state(run.mesh, run.field, run.particles, state, step_file(o.output, "state", step));
  }
}
} // namespace

void run_simulation(CaseArguments &case_args, bool allow_unused, int mpi_thread_level) {
  auto options = read_run_options(case_args);
  auto &state = options.state;
  auto &ignored = options.ignored;
  const auto ignore = [&](const std::vector<std::string> &names) {
    ignored.insert(ignored.end(), names.begin(), names.end());
  };
  double start = MPI_Wtime();
  auto raw = root_mesh(options, case_args.config);
  if (flag_option("-mesh_only")) {
    ignore(mesh_only_ignored_options(case_args));
    validate_unused_options(allow_unused, ignored);
    MPI_Barrier(PETSC_COMM_WORLD);
    return;
  }
  auto mesh = load_mesh(options, std::move(raw), case_args.config);
  const double charge_scale = initial_charge_scale(mesh, options.physics);
  RunTotals totals;
  totals.mesh_seconds = global_max(MPI_Wtime() - start, mesh.comm);
  start = MPI_Wtime();
  auto field_options = state.field;
  field_options.warm_start = true;
  field_options.conduction_step = state.dt * options.physics.surface_charging_factor;
  Field field(
      mesh, state.epsilon,
      [bottom = state.bottom, top = state.top](const Node &node) { return node.boundary == 10 ? bottom : top; },
      field_options);
  // KSPSetUp reads nested PC options before any initialization/advance can
  // fail. Keep unknown-option errors ahead of production computation.
  field.setup_solver();
  ignore(absent_surface_options(mesh, options.physics));
  validate_unused_options(allow_unused, ignored);

  ParticleSet particles(mesh);
  load_particles(options, particles, field);
  if (!options.restarted()) state.initial_charge = particles.plasma_charge() + particles.surface_charge();
  state.physics = particles.physics;
  Run run{options, mesh, field, particles, mpi_thread_level, totals};
  prepare_first_step(run);
  const auto resolution =
      numerical_report(mesh, particles.physics, state.dt, (options.steps - options.initial_step) * state.dt) +
      conduction_report(field);
  run.totals.setup_seconds = global_max(MPI_Wtime() - start, mesh.comm);
  if (mesh.rank == 0) {
    std::filesystem::create_directories(options.output);
    write_run_config(run, case_args, resolution);
  }
  RunLogs logs(run);
  LoadBalancer balancer(options.balance);
  if (mesh.rank == 0) announce(run, resolution);
  logs.balance(options.initial_step, run.totals.initial_balance);

  const CoreWaker waker;
  MPI_Barrier(mesh.comm); // rank 0 has written files: waiting for that is not work of the other ranks
  phase_clock().start();
  const auto initial_rounds = particles.exchange_rounds;
  StepReduction reduction(mesh.comm);
  const auto report_last = [&]() {
    if (const auto record = reduction.finish()) report(run, logs, *record, charge_scale);
  };
  for (int step = options.initial_step; step <= options.steps; ++step) {
    StepRecord now;
    now.step = step;
    if (step > options.initial_step)
      advance(run, balancer, logs, step, now);
    const PhaseScope diagnostics_scope(Phase::diagnostics);
    if (step == options.initial_step) {
      const double charge = particles.plasma_charge(), energy = particles.kinetic_energy(); // of all ranks
      if (mesh.rank == 0) {
        now.sums.plasma_charge = charge;
        now.sums.kinetic_energy = energy;
      }
    }
    measure(run, now);
    report_last();
    reduction.start(std::move(now));
    const PhaseScope output_scope(Phase::output);
    if (snapshot_due(options, step) || checkpoint_due(options, step)) {
      report_last(); // the logs hold every step up to a state before the state is written
      logs.drain();
    } else
      logs.commit();
    write_step_output(run, state, step);
    if (step > options.initial_step && every(options.phase_every, step - options.initial_step)) logs.phases(step);
  }
  logs.drain();
  phase_clock().stop();
  run.totals.exchange_rounds = particles.exchange_rounds - initial_rounds;
  write_summary(run);
}
} // namespace ps
