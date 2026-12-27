#include "simulation.hpp"
#include "case_internal.hpp"
#include "run_report.hpp"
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
  // A resumed run keeps its saved partition, so that the same rank count
  // continues bit-identically.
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
void advance(Run &run, RunLogs &logs, int step, StepDiagnostics &now) {
  const auto &options = run.options;
  auto &mesh = run.mesh;
  auto &field = run.field;
  auto &particles = run.particles;
  auto &totals = run.totals;
  const double dt = options.state.dt, time = run.time(step);
  const auto seconds_since = [&](double start) { return global_max(MPI_Wtime() - start, mesh.comm); };
  const double step_start = MPI_Wtime();
  particles.advance(field, dt, static_cast<std::uint64_t>(step));
  const auto &weights = options.physics.weights;
  if (weights.mode != "none" && step % weights.every == 0) {
    totals.weight_control += global_max(particles.weight_control_seconds, mesh.comm);
    ++totals.weight_control_steps;
  }
  if (options.particle_sort_every > 0 && step % options.particle_sort_every == 0) {
    const double sort_start = MPI_Wtime();
    particles.sort_by_cell();
    totals.sort += seconds_since(sort_start);
  }
  now.drift_seconds = seconds_since(step_start);
  const double solve_start = MPI_Wtime();
  const bool ema_update = particles.averages.due(step, time);
  particles.deposit(field, ema_update ? &particles.averages.deposition : nullptr);
  field.solve();
  particles.conduct(field);
  now.solve_seconds = seconds_since(solve_start);
  const auto finished = particles.finish_step(field);
  now.plasma_charge = finished[0];
  now.kinetic_energy = finished[1];
  if (particles.sheath && particles.sheath->end_step(field, step, dt)) logs.sheath(step);
  {
    const PhaseScope scope(Phase::sample);
    particles.observables.sample(field, particles, time, dt);
    particles.averages.sample(field, particles, step, dt);
  }
  totals.solve += now.solve_seconds;
  totals.drift += now.drift_seconds;
  if (options.balance.every > 0 && step % options.balance.every == 0 && step < options.steps) {
    const auto result = rebalance(mesh, particles, field, options.balance);
    totals.balance += result.seconds;
    totals.add(result);
    logs.balance(step, result);
  }
  totals.advance += seconds_since(step_start);
}
// Sums the other quantities of the diagnostics over the ranks, and stops the run where the
// charge that left the plasma does not arrive on a surface, an electrode or outside the box.
void measure(const Run &run, double charge_scale, StepDiagnostics &now) {
  const auto &p = run.particles;
  const auto &field = run.field;
  const auto comm = run.mesh.comm;
  now.surface_charge = p.surface_charge();
  now.electrode_charge = global_sum(p.electrode_charge, comm);
  now.external_charge = global_sum(p.external_charge, comm);
  const double plasma = now.plasma_charge, surface = now.surface_charge, electrode = now.electrode_charge,
               external = now.external_charge, initial = run.options.state.initial_charge;
  now.charge_defect = plasma + surface + electrode - external - initial;
  now.field_energy = field.energy();
  now.absorbed_energy = global_sum(p.absorbed_energy, comm);
  now.particles = p.count();
  now.external_energy = global_sum(p.external_energy, comm);
  now.emitted_energy = global_sum(p.emitted_energy, comm);
  now.reflection_heat = global_sum(p.reflection_heat, comm);
  now.surface_events = {p.surface_hops, p.surface_slides};
  MPI_Allreduce(MPI_IN_PLACE, now.surface_events.data(), 2, MPI_UINT64_T, MPI_SUM, comm);
  now.sliding_heat = global_sum(p.sliding_heat, comm);
  now.weight_events = {p.weight_splits, p.weight_children, p.weight_merges, p.weight_removed};
  MPI_Allreduce(MPI_IN_PLACE, now.weight_events.data(), 4, MPI_UINT64_T, MPI_SUM, comm);
  now.weight_potential_change = global_sum(p.weight_potential_change, comm);
  now.weight_kinetic_change = global_sum(p.weight_kinetic_change, comm);
  const double scale = charge_scale + std::abs(plasma) + std::abs(surface) + std::abs(electrode) +
                       std::abs(external) + std::abs(initial);
  require(std::abs(now.charge_defect) < 1e-10 * scale, "Particle/surface/electrode charge balance failed");
  require(std::abs(field.load_sum() - plasma - surface) < 1e-10 * scale, "Deposited charge mismatch");
}
bool every(int interval, int step) { return interval > 0 && step % interval == 0; }
void write_step_output(const Run &run, RunState &state, RunLogs &logs, int step) {
  const auto &o = run.options;
  const bool snapshot = step == o.steps || every(o.output_every, step);
  const bool checkpoint = step > o.initial_step && every(o.checkpoint_every, step);
  // The logs hold every step up to a state before the state is written.
  if (snapshot || checkpoint) logs.drain();
  else logs.commit();
  if (snapshot && o.writes("vtk")) write_output(run.mesh, run.field, run.particles, o.output, step);
  if ((snapshot && o.writes("hdf5")) || checkpoint) {
    state.step = step;
    write_state(run.mesh, run.field, run.particles, state, step_file(o.output, "state", step));
  }
}
} // namespace

void run_simulation(CaseArguments &case_args, DataExport &data_export, bool allow_unused, int mpi_thread_level) {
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
  if (mesh.rank == 0) announce(run, resolution);
  logs.balance(options.initial_step, run.totals.initial_balance);
  data_export.define(mesh);

  phase_clock().start();
  const auto initial_rounds = particles.exchange_rounds;
  for (int step = options.initial_step; step <= options.steps; ++step) {
    StepDiagnostics now;
    if (step > options.initial_step)
      advance(run, logs, step, now);
    const PhaseScope diagnostics_scope(Phase::diagnostics);
    if (step == options.initial_step) {
      now.plasma_charge = particles.plasma_charge();
      now.kinetic_energy = particles.kinetic_energy();
    }
    measure(run, charge_scale, now);
    logs.diagnostics(step, now);
    logs.surface(step);
    const PhaseScope output_scope(Phase::output);
    // The run before a restart has sent the state that this one starts from.
    if (step > options.initial_step || !options.restarted()) data_export.publish(field, particles, step, run.time(step));
    write_step_output(run, state, logs, step);
    if (step > options.initial_step && every(options.phase_every, step - options.initial_step)) logs.phases(step);
  }
  logs.drain();
  phase_clock().stop();
  run.totals.exchange_rounds = particles.exchange_rounds - initial_rounds;
  write_summary(run);
}
} // namespace ps
