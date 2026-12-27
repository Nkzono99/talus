#include "run_report.hpp"
#include "talus/options.hpp"
#include "talus/parallel.hpp"
#include "talus/memory_policy.hpp"
#include "talus/particle_kernels.hpp"
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <type_traits>
#include <utility>

namespace ps {
void RunTotals::add(const BalanceResult &result) {
  rebalances += result.changed ? 1 : 0;
  moved_cells += result.moved_cells;
  moved_particles += result.moved_particles;
}

namespace {
// Integrals of 1, 1/h and 1/h^2 over a volume or an area; h = (6 V)^(1/3) is the edge of a cell.
struct EdgeIntegrals {
  double measure = 0, inverse = 0, inverse_square = 0;
  void add(double weight, double edge) {
    measure += weight;
    inverse += weight / edge;
    inverse_square += weight / (edge * edge);
  }
};
struct CellSizes {
  double h_max = 0, smallest_surface_cell = 0;
  bool has_surface = false;
  EdgeIntegrals plasma, surface; // of the plasma, and of the surfaces that emit or charge
  double volume_square = 0;      // sum of V^2 over the plasma cells
};
CellSizes cell_sizes(const Mesh &mesh, const Physics &model) {
  std::set<int> emitters;
  for (const auto &entry : model.surfaces)
    if (entry.second.photo_flux > 0 || entry.second.thermal_flux > 0) emitters.insert(entry.first);
  // The surfaces whose cells count below: those that emit, or else the dielectrics and floating conductors.
  const auto counted = [&](int tag) {
    return emitters.empty() ? tag == 30 || valid_floating_tag(tag) : emitters.count(tag) > 0;
  };
  CellSizes sizes;
  auto &[h_max, surface_min, has_surface, plasma, surface, volume_square] = sizes;
  double volume_min = std::numeric_limits<double>::max();
  surface_min = volume_min;
  for (const auto &c : mesh.cells) {
    double h = std::numeric_limits<double>::max();
    for (const auto &g : c.grad)
      h = std::min(h, 1 / norm(g));
    h_max = std::max(h_max, h);
    if (c.material != 1) continue;
    volume_min = std::min(volume_min, c.volume);
    double area = 0;
    for (int face = 0; face < 4; ++face)
      if (c.boundary[face] > 0 && c.boundary[face] != 40) {
        surface_min = std::min(surface_min, c.volume);
        if (counted(c.boundary[face])) area += 3 * c.volume * norm(c.grad[face]);
      }
    const double edge = std::cbrt(6 * c.volume);
    volume_square += c.volume * c.volume;
    plasma.add(c.volume, edge);
    surface.add(area, edge);
  }
  std::array<double, 7> sums{plasma.measure,  plasma.inverse,  plasma.inverse_square, surface.measure,
                             surface.inverse, surface.inverse_square, volume_square};
  MPI_Allreduce(MPI_IN_PLACE, sums.data(), 7, MPI_DOUBLE, MPI_SUM, mesh.comm);
  plasma = {sums[0], sums[1], sums[2]};
  surface = {sums[3], sums[4], sums[5]};
  volume_square = sums[6];
  h_max = global_max(h_max, mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, &surface_min, 1, MPI_DOUBLE, MPI_MIN, mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, &volume_min, 1, MPI_DOUBLE, MPI_MIN, mesh.comm);
  has_surface = surface_min != std::numeric_limits<double>::max();
  if (!has_surface) surface_min = volume_min;
  if (surface.measure == 0) surface = plasma;
  return sizes;
}
// Noise of the space charge, sum of n q^2 w: in the plasma, and next to a surface that emits.
struct ChargeNoise {
  double plasma = 0, surface = 0;
};
ChargeNoise charge_noise(const Physics &model, const CellSizes &sizes) {
  ChargeNoise noise;
  for (std::size_t i = 0; i < model.species.size(); ++i) {
    const auto &s = model.species[i];
    // With volume-proportional weights, heavy particles of large cells move into small ones.
    const double weight =
        model.equal_weight || s.ppc == 0
            ? s.macro_weight
            : std::max(s.macro_weight, s.density * sizes.volume_square / sizes.plasma.measure / s.ppc);
    noise.plasma += s.density * s.charge * s.charge * weight;
    noise.surface += (s.density * weight + emitted_population(model, i)[0] * s.macro_weight) * s.charge * s.charge;
  }
  return noise;
}
void species_report(std::ostream &out, const Physics &model, std::size_t i, const CellSizes &sizes,
                    const ChargeNoise &noise, double hmin, double dt, double duration) {
  const auto &s = model.species[i];
  const auto &plasma = sizes.plasma, &surface = sizes.surface;
  const auto prefix = "species_" + std::to_string(i) + "_";
  const double temperature = (s.temperature[0] + s.temperature[1] + s.temperature[2]) / 3;
  const auto emitted = emitted_population(model, i);
  const double surface_temperature = emitted[0] > s.density ? emitted[1] : temperature;
  // Upper bounds for particles that stay in the box, or next to the surface, during the whole run.
  const double heating =
      s.density > 0
          ? duration * heating_rate(s, temperature, noise.plasma, plasma.inverse_square / plasma.measure, dt)
          : 0;
  const double surface_heating =
      duration * heating_rate(s, surface_temperature, noise.surface, surface.inverse_square / surface.measure, dt);
  const double self_energy = surface_temperature > 0 ? .12 * s.charge * s.charge * s.macro_weight * surface.inverse /
                                                           surface.measure / surface_temperature
                                                     : 0;
  const double thermal = std::sqrt(*std::max_element(s.temperature.begin(), s.temperature.end()) / s.mass);
  const double drift = norm(s.drift), thermal_ratio = thermal * dt / hmin;
  const double expected = s.density * sizes.smallest_surface_cell / s.macro_weight;
  const double self_field = .07 * std::abs(s.charge) * s.macro_weight / (hmin * hmin);
  const double sheath_field = std::sqrt(s.density * temperature);
  out << prefix << "name=" << s.name << '\n'
      << prefix << "thermal_speed=" << thermal << '\n'
      << prefix << "drift_speed=" << drift << '\n'
      << prefix << "thermal_dt_over_h_min=" << thermal_ratio << '\n'
      << prefix << "drift_dt_over_h_min=" << drift * dt / hmin << '\n'
      << prefix << "macro_weight=" << s.macro_weight << '\n'
      << prefix << "expected_particles_smallest_surface_cell=" << expected << '\n'
      << prefix << "self_field_scale=" << self_field << '\n'
      << prefix << "sheath_field_scale=" << sheath_field << '\n'
      << prefix << "heating_over_run_plasma=" << heating << '\n'
      << prefix << "heating_over_run_surface=" << surface_heating << '\n'
      << prefix << "self_energy_over_temperature_surface=" << self_energy << '\n';
  if (emitted[0] > 0)
    out << prefix << "emitted_density=" << emitted[0] << '\n'
        << prefix << "emitted_debye_over_h_surface="
        << std::sqrt(emitted[1] / (emitted[0] * s.charge * s.charge)) * surface.inverse / surface.measure << '\n';
  if (s.density > 0 && temperature > 0)
    out << prefix << "h_min_over_lambda_D=" << hmin * std::sqrt(s.density * s.charge * s.charge / temperature) << '\n'
        << prefix << "self_field_over_sheath=" << self_field / sheath_field << '\n';
  else
    out << prefix << "h_min_over_lambda_D=undefined (zero density or temperature)\n"
        << prefix << "self_field_over_sheath=undefined (zero sheath scale)\n";
  const auto warn = [&]() -> std::ostream & { return out << "WARNING: " << s.name << ' '; };
  if (thermal_ratio > .3 || drift * dt / hmin > .3)
    warn() << "speed * dt / h_min > 0.3; check timestep convergence.\n";
  if (s.density > 0 && expected < 1)
    warn() << "expected macro particles per smallest surface cell < 1.\n";
  if (sheath_field > 0 && self_field > .1 * sheath_field)
    warn() << "single-particle self field exceeds 10% of sheath scale.\n";
  if (std::max(heating, surface_heating) > .1)
    warn() << "particles that stay for the whole run may heat up numerically by "
           << std::lround(100 * std::max(heating, surface_heating)) << "%; use a smaller dt or more particles.\n";
  if (self_energy > .05)
    warn() << "self energy of one macro particle at the surface exceeds 5% of the temperature; use more particles.\n";
  if (emitted[0] > 0 && emitted[1] / (emitted[0] * s.charge * s.charge) <
                            surface.measure / surface.inverse * surface.measure / surface.inverse)
    warn() << "Debye length at the emitting surface is smaller than the surface cells.\n";
}
} // namespace
std::string numerical_report(const Mesh &mesh, const Physics &model, double dt, double duration) {
  const auto sizes = cell_sizes(mesh, model);
  const auto noise = charge_noise(model, sizes);
  std::ostringstream out;
  out << "weight_control=" << model.weights.mode << "\nweight_target_ppc=" << model.weights.target_ppc
      << "\nweight_every=" << model.weights.every << "\nweight_max_ppc=" << model.weights.max_ppc << '\n';
  if (model.weights.mode != "none")
    out << "weight_resolution_note=macro_weight/expected occupancy below describe birth weights before control\n";
  out << std::setprecision(17) << "h_min=" << mesh.hmin << "\nh_max=" << sizes.h_max
      << "\nsmallest_surface_cell_volume=" << sizes.smallest_surface_cell
      << "\nsurface_cell_fallback_to_volume=" << !sizes.has_surface
      << "\nh_plasma_mean=" << sizes.plasma.measure / sizes.plasma.inverse
      << "\nh_surface_mean=" << sizes.surface.measure / sizes.surface.inverse << '\n';
  for (std::size_t i = 0; i < model.species.size(); ++i)
    species_report(out, model, i, sizes, noise, mesh.hmin, dt, duration);
  return out.str();
}

std::string conduction_report(const Field &field) {
  std::ostringstream out;
  out << std::setprecision(17);
  if (!field.conducted) return "";
  const auto &o = field.options;
  std::vector<int> present(o.conductivity.size());
  for (const auto &c : field.mesh.cells)
    if (c.material > 1) present[c.material - 2] = 1;
  MPI_Allreduce(MPI_IN_PLACE, present.data(), mpi_count(present.size()), MPI_INT, MPI_MAX, field.mesh.comm);
  bool coarse = false;
  for (std::size_t k = 0; k < o.conductivity.size(); ++k) {
    if (!present[k] || (o.conductivity[k] == 0 && o.surface_conductivity[k] == 0)) continue;
    const auto name = "dielectric_" + std::to_string(2 + k);
    out << name << "_conductivity=" << o.conductivity[k] << '\n'
        << name << "_surface_conductivity=" << o.surface_conductivity[k] << '\n';
    if (o.conductivity[k] == 0) continue;
    const double relaxation = field.permittivity[2 + k] / o.conductivity[k];
    out << name << "_charge_relaxation_time=" << relaxation << '\n';
    coarse = coarse || relaxation < 10 * o.conduction_step;
  }
  if (out.str().empty()) return "WARNING: a conductivity is set, but no dielectric of the mesh takes it.\n";
  if (coarse)
    out << "conduction_note=charge relaxation takes less than 10 steps: the steady state holds, the decay is not resolved\n";
  return out.str();
}

void write_run_config(const Run &run, const CaseArguments &case_args, const std::string &resolution) {
  const auto &o = run.options;
  const auto &state = o.state;
  const auto &mesh = run.mesh;
  const auto &particles = run.particles;
  std::ofstream config(o.output + "/run_config.txt");
  require(bool(config), "Cannot write run configuration");
  config << std::setprecision(17) << o.restart_overrides;
  if (o.restarted())
    config << "restart_average_effective_start=" << particles.observables.window_start << '\n'
           << "restart_average_policy=changed settings discard old integrals; no past samples reconstructed\n";
  else
    config << "input_mesh=" << o.mesh_file << "\nn=" << o.n << "\namplitude=" << o.amplitude
           << "\ngrading=" << o.grading << "\ndielectric_generator=" << o.dielectric << '\n';
  config << "distributed_mesh=" << o.distributed_mesh << "\nmesh_state=" << o.mesh_state << "\nsteps=" << o.steps
         << "\ndt=" << state.dt << "\nepsilon=" << state.epsilon << "\nmaterial_epsilon=";
  for (std::size_t i = 0; i < state.field.material_epsilon.size(); ++i)
    config << (i ? "," : "") << state.field.material_epsilon[i];
  config << "\nseed=" << particles.physics.seed << "\nrandom_algorithm=" << random_algorithm
         << "\nphysics_options=physics.opts"
         << "\nvoltage_bottom=" << state.bottom << "\nvoltage_top=" << state.top
         << "\nperiodic=" << mesh.options.periodic[0] << ',' << mesh.options.periodic[1] << ','
         << mesh.options.periodic[2] << "\nrestart=" << o.restart << "\ninitial_step=" << o.initial_step
         << "\noutput_format=" << o.format << "\ncheckpoint_every=" << o.checkpoint_every
         << "\nphase_every=" << o.phase_every << "\nsurface_average_start=" << state.surface.average_start
         << "\nsurface_average_reset_every=" << state.surface.reset_every
         << "\nsurface_flux_filter=" << state.surface.filter << "\nema_tau=" << state.ema.tau
         << "\nema_start=" << state.ema.start << "\nema_every=" << state.ema.every
         << "\nema_effective_start=" << particles.averages.effective_start
         << "\nneutralizing_background=" << state.field.neutralizing_background
         << "\nfree_space=" << state.field.free_space << "\nbem_matrix_free=" << state.field.bem_matrix_free
         << "\nranks=" << mesh.size << "\nthreads=" << thread_count() << "\nmpi_thread_level=" << run.mpi_thread_level
         << "\nbalance_initial=" << o.balance.initial << "\nbalance_every=" << o.balance.every
         << "\nbalance_measured=" << o.balance.measured
         << "\nbalance_cell_weight=" << o.balance.cell_weight
         << "\nbalance_particle_weight=" << o.balance.particle_weight
         << "\nbalance_walk_weight=" << o.balance.walk_weight << "\nbalance_threshold=" << o.balance.threshold
         << "\nhalo_layers=" << mesh.halo_layers << "\nbalance_min_improvement=" << o.balance.min_improvement
         << "\nparticle_sort_every=" << o.particle_sort_every << "\nparticle_kernels=" << kernel_name()
         << "\npages_can_move=" << pages_can_move()
         << "\npoisson_solver=" << run.field.solver_name() << '\n'
         << resolution;
  config.close();
  require(bool(config), "Run configuration write failed");

  const auto physics = particles.physics.options();
  std::ofstream physics_config(o.output + "/physics.opts");
  physics_config << physics;
  physics_config.close();
  // Persist actual species defaults and automatic macro weights as read by the run.
  std::istringstream lines(physics);
  for (std::string line; std::getline(lines, line);) {
    const auto space = line.find(' ');
    if (space != std::string::npos) observed_options()[line.substr(0, space)] = line.substr(space + 1);
  }
  case_args.write_resolved(o.output, !o.mesh_file.empty()    ? o.mesh_file
                                     : !o.mesh_state.empty() ? o.mesh_state
                                                             : o.restart);
  require(bool(physics_config), "Physics configuration write failed");
}

void write_summary(const Run &run) {
  const auto &mesh = run.mesh;
  const auto &p = run.particles;
  const auto &totals = run.totals;
  const auto &initial = totals.initial_balance;
  const int steps = run.options.steps - run.options.initial_step;
  auto phase_max = phase_clock().seconds, phase_sum = phase_max;
  MPI_Allreduce(MPI_IN_PLACE, phase_max.data(), phase_count, MPI_DOUBLE, MPI_MAX, mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, phase_sum.data(), phase_count, MPI_DOUBLE, MPI_SUM, mesh.comm);
  const auto largest = [&](double value) { return global_max(value, mesh.comm); };
  const double max_cells = largest(mesh.cells.size()), max_halo = largest(mesh.halo_home.size()),
               max_nodes = largest(mesh.nodes.size()), max_particles = largest(p.particles.size());
  const auto load = load_stats(mesh, p, run.options.balance);
  const double peak = peak_rss_bytes(), max_peak = largest(peak), sum_peak = global_sum(peak, mesh.comm);
  const double max_wall_records = largest(p.peak_wall_records);
  std::uint64_t events[] = {p.dielectric_hits, p.electrode_hits, p.migrations,   p.injected,      p.emitted,
                            p.escaped,         p.reflected,      p.surface_hops, p.surface_slides};
  MPI_Allreduce(MPI_IN_PLACE, events, 9, MPI_UINT64_T, MPI_SUM, mesh.comm);
  if (mesh.rank != 0) return;
  std::ofstream summary(run.options.output + "/summary.txt");
  require(bool(summary), "Cannot write summary");
  summary << std::setprecision(17) << "ranks=" << mesh.size << "\ncells=" << mesh.global_cells
          << "\nthreads=" << thread_count() << "\nmpi_thread_level=" << run.mpi_thread_level
          << "\nmax_rank_peak_rss_bytes=" << max_peak << "\nsum_rank_peak_rss_bytes=" << sum_peak
          << "\nnodes=" << mesh.global_nodes << "\nparticle_record_bytes=" << ParticleStore::bytes
          << "\nwall_record_bytes=" << sizeof(ParticleWallState)
          << "\nmax_rank_wall_record_capacity=" << max_wall_records << "\nmax_halo_cells=" << max_halo
          << "\nmax_local_cells=" << max_cells << "\nmax_local_nodes=" << max_nodes
          << "\nmax_local_particles=" << max_particles << "\nmesh_seconds=" << totals.mesh_seconds
          << "\nsetup_seconds=" << totals.setup_seconds << "\nsolve_seconds=" << totals.solve
          << "\ndrift_seconds=" << totals.drift << "\nadvance_seconds=" << totals.advance
          << "\nparticle_sort_seconds=" << totals.sort << "\nweight_control_seconds=" << totals.weight_control
          << "\nweight_control_steps=" << totals.weight_control_steps
          << "\nweight_control_seconds_per_step=" << (steps > 0 ? totals.weight_control / steps : 0)
          << "\nweight_control_seconds_per_call="
          << (totals.weight_control_steps ? totals.weight_control / totals.weight_control_steps : 0)
          << "\ninitial_balance_seconds=" << initial.seconds << "\nbalance_seconds=" << totals.balance
          << "\nrebalances=" << totals.rebalances << "\nbalance_moved_cells=" << totals.moved_cells
          << "\nbalance_moved_particles=" << totals.moved_particles
          << "\ninitial_work_imbalance_before=" << initial.before.work_imbalance
          << "\ninitial_work_imbalance_after=" << initial.after.work_imbalance
          << "\ninitial_particle_imbalance_before=" << initial.before.particle_imbalance
          << "\ninitial_particle_imbalance_after=" << initial.after.particle_imbalance
          << "\nfinal_work_imbalance=" << load.work_imbalance
          << "\nfinal_particle_imbalance=" << load.particle_imbalance;
  const char *const names[] = {"dielectric_hits", "electrode_hits", "migrations",   "injected",      "emitted",
                               "escaped",         "reflected",      "surface_hops", "surface_slides"};
  for (int i = 0; i < 9; ++i) summary << '\n' << names[i] << '=' << events[i];
  summary << "\nexchange_rounds=" << totals.exchange_rounds << '\n';
  for (int i = 0; i < phase_count; ++i)
    summary << "phase_" << phase_name(i) << "_mean_seconds=" << phase_sum[i] / mesh.size << "\nphase_"
            << phase_name(i) << "_max_seconds=" << phase_max[i] << '\n';
  summary.close();
  require(bool(summary), "Summary write failed");
  std::cout << "completed " << run.options.steps << " steps; dielectric_hits=" << events[0]
            << " electrode_hits=" << events[1] << " migrations=" << events[2] << " rebalances=" << totals.rebalances
            << " work_imbalance=" << load.work_imbalance << "; output=" << run.options.output << '\n';
}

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
namespace {
constexpr std::size_t sums_width = sizeof(StepSums) / sizeof(double), seconds_width = sizeof(StepSeconds) / sizeof(double);
constexpr int reduction_tag = 6;
}
StepReduction::StepReduction(MPI_Comm c) : comm(c) {
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  group = static_cast<int>(std::ceil(std::sqrt(size)));
}
void StepReduction::send(int destination) {
  auto &[values, members, groups, sends] = *buffers;
  MPI_Isend(values.data(), mpi_count(values.size()), MPI_DOUBLE, destination, reduction_tag, comm, &sends.emplace_back());
}
// From the ranks at this distance from each other behind this one.
void StepReduction::expect(Incoming &from, int end, int stride) {
  const auto count = buffers->values.size();
  from.values.resize((end - rank - 1) / stride * count);
  auto *next = from.values.data();
  for (int other = rank + stride; other < end; other += stride, next += count)
    MPI_Irecv(next, mpi_count(count), MPI_DOUBLE, other, reduction_tag, comm, &from.requests.emplace_back());
}
void StepReduction::add(Incoming &from) {
  MPI_Waitall(mpi_count(from.requests.size()), from.requests.data(), MPI_STATUSES_IGNORE);
  from.requests.clear();
  auto &values = buffers->values;
  const auto sums = values.size() - seconds_width;
  for (std::size_t i = 0; i < from.values.size(); ++i) {
    const double value = from.values[i];
    double &to = values[i % values.size()];
    to = i % values.size() < sums ? to + value : std::max(to, value);
  }
  from.values.clear();
}
void StepReduction::start(StepRecord next) {
  static_assert(std::is_trivially_copyable_v<StepSums> && std::is_trivially_copyable_v<StepSeconds>);
  require(!record, "The previous reduction is not finished");
  auto &[values, members, groups, sends] = *buffers;
  values.resize(sums_width + next.surface.size() + seconds_width);
  std::memcpy(values.data(), &next.sums, sizeof(StepSums));
  std::copy(next.surface.begin(), next.surface.end(), values.begin() + sums_width);
  std::memcpy(values.data() + values.size() - seconds_width, &next.seconds, sizeof(StepSeconds));
  record = std::move(next);
  passed_on = false;
  if (rank % group == 0) expect(members, std::min(rank + group, size), 1);
  else send(rank - rank % group);
  if (rank == 0) expect(groups, size, group);
}
void StepReduction::pass_on() {
  if (!record || passed_on) return;
  const PhaseScope scope(Phase::exchange);
  passed_on = true;
  add(buffers->members);
  if (rank > 0 && rank % group == 0) send(0);
}
std::optional<StepRecord> StepReduction::finish() {
  if (!record) return {};
  pass_on();
  const PhaseScope scope(Phase::exchange);
  auto &[values, members, groups, sends] = *buffers;
  add(groups);
  MPI_Waitall(mpi_count(sends.size()), sends.data(), MPI_STATUSES_IGNORE);
  sends.clear();
  std::memcpy(&record->sums, values.data(), sizeof(StepSums));
  std::copy_n(values.begin() + sums_width, record->surface.size(), record->surface.begin());
  std::memcpy(&record->seconds, values.data() + values.size() - seconds_width, sizeof(StepSeconds));
  return std::exchange(record, {});
}

std::ostream *RunLogs::open(const char *name, int digits) {
  auto &log = files.open(run.options.output + '/' + name);
  log << std::setprecision(digits);
  return &log;
}
RunLogs::RunLogs(const Run &r) : run(r), root(r.mesh.rank == 0) {
  if (!root) return;
  const auto &sheath = run.particles.sheath;
  diagnostics_log = open("diagnostics.csv");
  *diagnostics_log << "step,time,particles,q_plasma,q_surface,q_electrode,charge_defect,kinetic_energy,"
                      "field_energy,absorbed_kinetic_energy,ksp_iterations,poisson_relative_residual,"
                      "solve_seconds,drift_seconds,q_external,external_energy,emitted_energy,reflection_heat,"
                      "q_background,surface_hops,surface_slides,sliding_heat";
  for (const auto &body : run.field.floating_charge)
    *diagnostics_log << ",floating_" << body.first << "_charge,floating_" << body.first << "_potential";
  *diagnostics_log << ",weight_splits,weight_children,weight_merges,weight_removed,weight_potential_change,"
                      "weight_kinetic_change\n";
  if (!run.particles.reservoir_feedback.empty()) {
    reservoir_log = open("reservoir.csv");
    *reservoir_log << "step,time,tag,species,updates,sample_time,measured_density,target_density,log_scale,"
                      "flux_scale,layer_volume,saturated\n";
  }
  if (sheath) {
    sheath_log = open("sheath.csv");
    spectrum_log = open("sheath_spectrum.csv");
    sheath->csv_header(*sheath_log);
    sheath->spectrum_header(*spectrum_log);
    if (!run.options.restarted()) sheath->csv(*sheath_log, run.time(run.options.initial_step));
  }
  if (run.options.phase_every > 0) {
    phase_log = open("phases.csv", 6);
    *phase_log << "step,steps,ranks";
    for (int i = 0; i < phase_count; ++i)
      *phase_log << ',' << phase_name(i) << "_mean," << phase_name(i) << "_max";
    *phase_log << '\n';
  }
  surface_log = open("surface.csv", 6);
  run.particles.observables.csv_header(*surface_log);
  balance_log = open("load_balance.csv");
  *balance_log << "step,changed,work_before,work_after,particles_before,particles_after,"
                  "moved_cells,moved_particles,seconds\n";
}
void RunLogs::balance(int step, const BalanceResult &result) {
  *balance_log << step << ',' << result.changed << ',' << result.before.work_imbalance << ','
               << result.after.work_imbalance << ',' << result.before.particle_imbalance << ','
               << result.after.particle_imbalance << ',' << result.moved_cells << ',' << result.moved_particles
               << ',' << result.seconds << '\n';
}
void RunLogs::sheath(int step) {
  if (!root) return;
  run.particles.sheath->csv(*sheath_log, run.time(step));
  run.particles.sheath->spectrum(*spectrum_log);
}
void RunLogs::step(const StepRecord &record, double charge_defect) {
  if (!root) return;
  const int step = record.step;
  const auto &d = record.sums;
  const auto count = [](double sum) { return static_cast<std::uint64_t>(sum); };
  auto &out = *diagnostics_log;
  out << step << ',' << run.time(step) << ',' << count(d.particles) << ',' << d.plasma_charge << ','
      << d.surface_charge << ',' << d.electrode_charge << ',' << charge_defect << ',' << d.kinetic_energy << ','
      << d.field_energy + record.exterior_energy << ',' << d.absorbed_energy << ',' << record.iterations << ','
      << record.relative_residual << ',' << record.seconds.solve << ',' << record.seconds.drift << ','
      << d.external_charge << ',' << d.external_energy << ',' << d.emitted_energy << ',' << d.reflection_heat << ','
      << record.neutralizing_charge << ',' << count(d.surface_hops) << ',' << count(d.surface_slides) << ','
      << d.sliding_heat;
  for (const auto &body : record.floating_charge)
    out << ',' << body.second << ',' << record.floating_potential.at(body.first);
  out << ',' << count(d.weight_splits) << ',' << count(d.weight_children) << ',' << count(d.weight_merges) << ','
      << count(d.weight_removed) << ',' << d.weight_potential_change << ',' << d.weight_kinetic_change << '\n';
  const auto &particles = run.particles;
  for (const auto &[key, state] : record.reservoirs) {
    const auto [tag, si] = key;
    const auto &s = particles.physics.species[si];
    *reservoir_log << step << ',' << run.time(step) << ',' << tag << ',' << si << ',' << state.updates << ','
                   << (state.updates ? run.time(step - 1) : 0) << ',' << state.measured_density << ','
                   << s.inflow_target_density.value_or(s.inflow().density) << ',' << state.log_scale << ','
                   << std::exp(state.log_scale) << ',' << particles.reservoir_layers.at(tag).volume << ','
                   << (std::abs(state.log_scale) >= std::log(particles.physics.reservoirs.at(tag).max_scale)) << '\n';
  }
  particles.observables.csv(*surface_log, step, run.time(step), record.surface.data());
}
void RunLogs::phases(int step) {
  const int every = run.options.phase_every, ranks = run.mesh.size;
  phase_clock().enter(Phase::output);
  auto mean = phase_clock().seconds;
  for (int i = 0; i < phase_count; ++i) mean[i] = (mean[i] - phase_mark[i]) / every;
  phase_mark = phase_clock().seconds;
  auto largest = mean, sum = mean;
  MPI_Reduce(mean.data(), largest.data(), phase_count, MPI_DOUBLE, MPI_MAX, 0, run.mesh.comm);
  MPI_Reduce(mean.data(), sum.data(), phase_count, MPI_DOUBLE, MPI_SUM, 0, run.mesh.comm);
  if (!root) return;
  *phase_log << step << ',' << every << ',' << ranks;
  for (int i = 0; i < phase_count; ++i) *phase_log << ',' << sum[i] / ranks << ',' << largest[i];
  *phase_log << '\n';
}
} // namespace ps
