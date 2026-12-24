#include "talus/case.hpp"
#include "case_internal.hpp"
#include "talus/options.hpp"
#include "talus/balance.hpp"
#include "talus/log_files.hpp"
#include "talus/output.hpp"
#include "talus/parallel.hpp"
#include "talus/particle_kernels.hpp"
#include "talus/phases.hpp"
#include "talus/state_io.hpp"
#include "talus/floating_verification.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

namespace ps {void verify_case(MPI_Comm);}
namespace {
int int_option(const char *name, int value) {
  PetscInt x = value;
  PS_PETSC(ps::OptionsGetInt(nullptr, nullptr, name, &x, nullptr));
  ps::require(x >= std::numeric_limits<int>::min() && x <= std::numeric_limits<int>::max(),
              "Integer option out of range");
  return static_cast<int>(x);
}
double real_option(const char *name, double x) {
  PS_PETSC(ps::OptionsGetReal(nullptr, nullptr, name, &x, nullptr));
  ps::require(ps::is_finite(x), std::string("Nonfinite option ") + name);
  return x;
}
std::string string_option(const char *name, const std::string &value) {
  char text[4096];
  PetscBool set = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetString(nullptr, nullptr, name, text, sizeof(text), &set));
  ps::observed_options()[name] = set ? text : value;
  return set ? text : value;
}
bool flag(const char *name, bool default_value = false) {
  PetscBool value = default_value ? PETSC_TRUE : PETSC_FALSE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, name, &value, nullptr));
  return value;
}
void validate_unused_options(bool allow, const std::vector<std::string> &ignored = {}) {
  // PETSc consumes these reporting options in PetscFinalize, after our audit.
  // Register them without changing the database or suppressing that report.
  PetscBool reporting = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, "-options_left", &reporting, nullptr));
  PS_PETSC(ps::OptionsHasName(nullptr, nullptr, "-options_view", &reporting));
  PetscInt count = 0;
  char **names = nullptr, **values = nullptr;
  PS_PETSC(PetscOptionsLeftGet(nullptr, &count, &names, &values));
  std::ostringstream message;
  for (PetscInt i = 0; i < count; ++i)
    message << ' ' << (names[i][0] == '-' ? "" : "-") << names[i];
  PS_PETSC(PetscOptionsLeftRestore(nullptr, &count, &names, &values));
  for (const auto &name : ignored) {
    PetscBool present = PETSC_FALSE;
    PS_PETSC(ps::OptionsHasName(nullptr, nullptr, name.c_str(), &present));
    if (present)
      message << ' ' << name << " (ignored by selected mode)";
  }
  if (!message.str().empty()) {
    const auto text = "Unused options at startup:" + message.str();
    ps::require(allow, text + "; remove them or use -allow_unused_options true");
    PS_PETSC(PetscPrintf(PETSC_COMM_WORLD, "WARNING: %s\n", text.c_str()));
  }
}
void verification_options(bool allow, bool regular, bool exterior) {
  // Verification modes build several solver objects later. Register their
  // selected backends now, including nested PC options, before running tests.
  int size;
  MPI_Comm_size(PETSC_COMM_WORLD, &size);
  int n = 2;
  while (6 * n * n * n < size) n += 2;
  for (bool open : {false, true}) {
    if (open ? !exterior : !regular) continue;
    auto mesh = ps::distribute_slab(n, 0, 1, false, PETSC_COMM_WORLD, {}, open);
    ps::FieldOptions options;
    options.free_space = open;
    ps::Field field(mesh, 1, {}, options);
    field.setup_solver();
  }
  validate_unused_options(allow);
}
std::string numerical_report(const ps::Mesh &mesh, const ps::Physics &model, double dt, double duration) {
  double hmax = 0, surface_min = std::numeric_limits<double>::max(), volume_min = surface_min;
  std::set<int> emitters;
  for (const auto &entry : model.surfaces)
    if (entry.second.photo_flux > 0 || entry.second.thermal_flux > 0) emitters.insert(entry.first);
  // The surfaces whose cells count below: those that emit, or else the dielectrics and floating conductors.
  const auto counted = [&](int tag) { return emitters.empty() ? tag == 30 || ps::valid_floating_tag(tag) : emitters.count(tag) > 0; };
  // Plasma volume and its integrals of 1/h and 1/h^2, then the same over the area of these surfaces; h = (6 V)^(1/3).
  std::array<double, 7> sums{}; // the last one: volume^2 of the plasma cells
  for (const auto &c : mesh.cells) {
    double h = std::numeric_limits<double>::max();
    for (const auto &g : c.grad)
      h = std::min(h, 1 / ps::norm(g));
    hmax = std::max(hmax, h);
    if (c.material == 1) {
      volume_min = std::min(volume_min, c.volume);
      double area = 0;
      for (int face = 0; face < 4; ++face)
        if (c.boundary[face] > 0 && c.boundary[face] != 40) {
          surface_min = std::min(surface_min, c.volume);
          if (counted(c.boundary[face])) area += 3 * c.volume * ps::norm(c.grad[face]);
        }
      const double edge = std::cbrt(6 * c.volume);
      sums[6] += c.volume * c.volume;
      for (int k = 0; k < 2; ++k) {
        const double weight = k == 0 ? c.volume : area;
        sums[3 * k] += weight;
        sums[3 * k + 1] += weight / edge;
        sums[3 * k + 2] += weight / (edge * edge);
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, sums.data(), 7, MPI_DOUBLE, MPI_SUM, mesh.comm);
  hmax = ps::global_max(hmax, mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, &surface_min, 1, MPI_DOUBLE, MPI_MIN, mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, &volume_min, 1, MPI_DOUBLE, MPI_MIN, mesh.comm);
  const bool has_surface = surface_min != std::numeric_limits<double>::max();
  if (!has_surface)
    surface_min = volume_min;
  std::ostringstream out;
  out << "weight_control=" << model.weights.mode << "\nweight_target_ppc="
      << model.weights.target_ppc << "\nweight_every=" << model.weights.every
      << "\nweight_max_ppc=" << model.weights.max_ppc << '\n';
  if (model.weights.mode != "none")
    out << "weight_resolution_note=macro_weight/expected occupancy below describe birth weights before control\n";
  out << std::setprecision(17) << "h_min=" << mesh.hmin << "\nh_max=" << hmax
      << "\nsmallest_surface_cell_volume=" << surface_min
      << "\nsurface_cell_fallback_to_volume=" << !has_surface << '\n';
  if (sums[3] == 0) std::copy_n(sums.begin(), 3, sums.begin() + 3);
  // Noise of the space charge, sum of n q^2 w: in the plasma, and next to a surface that emits.
  double noise = 0, surface_noise = 0;
  for (std::size_t i = 0; i < model.species.size(); ++i) {
    const auto &s = model.species[i];
    // With volume-proportional weights, heavy particles of large cells move into small ones.
    const double weight = model.equal_weight || s.ppc == 0 ? s.macro_weight : std::max(s.macro_weight, s.density * sums[6] / sums[0] / s.ppc);
    noise += s.density * s.charge * s.charge * weight;
    surface_noise += (s.density * weight + ps::emitted_population(model, i)[0] * s.macro_weight) * s.charge * s.charge;
  }
  out << "h_plasma_mean=" << sums[0] / sums[1] << "\nh_surface_mean=" << sums[3] / sums[4] << '\n';
  for (std::size_t i = 0; i < model.species.size(); ++i) {
    const auto &s = model.species[i];
    const auto prefix = "species_" + std::to_string(i) + "_";
    const double temperature = (s.temperature[0] + s.temperature[1] + s.temperature[2]) / 3;
    const auto emitted = ps::emitted_population(model, i);
    const double surface_temperature = emitted[0] > s.density ? emitted[1] : temperature;
    // Upper bounds for particles that stay in the box, or next to the surface, during the whole run.
    const double heating = s.density > 0 ? duration * ps::heating_rate(s, temperature, noise, sums[2] / sums[0], dt) : 0;
    const double surface_heating = duration * ps::heating_rate(s, surface_temperature, surface_noise, sums[5] / sums[3], dt);
    const double self_energy = surface_temperature > 0 ? .12 * s.charge * s.charge * s.macro_weight * sums[4] / sums[3] / surface_temperature : 0;
    const double thermal = std::sqrt(*std::max_element(s.temperature.begin(), s.temperature.end()) / s.mass);
    const double drift = ps::norm(s.drift), thermal_ratio = thermal * dt / mesh.hmin;
    const double expected = s.density * surface_min / s.macro_weight;
    const double self_field = .07 * std::abs(s.charge) * s.macro_weight / (mesh.hmin * mesh.hmin);
    const double sheath_field = std::sqrt(s.density * temperature);
    out << prefix << "name=" << s.name << '\n'
        << prefix << "thermal_speed=" << thermal << '\n'
        << prefix << "drift_speed=" << drift << '\n'
        << prefix << "thermal_dt_over_h_min=" << thermal_ratio << '\n'
        << prefix << "drift_dt_over_h_min=" << drift * dt / mesh.hmin << '\n'
        << prefix << "macro_weight=" << s.macro_weight << '\n'
        << prefix << "expected_particles_smallest_surface_cell=" << expected << '\n'
        << prefix << "self_field_scale=" << self_field << '\n'
        << prefix << "sheath_field_scale=" << sheath_field << '\n'
        << prefix << "heating_over_run_plasma=" << heating << '\n'
        << prefix << "heating_over_run_surface=" << surface_heating << '\n'
        << prefix << "self_energy_over_temperature_surface=" << self_energy << '\n';
    if (emitted[0] > 0)
      out << prefix << "emitted_density=" << emitted[0] << '\n'
          << prefix << "emitted_debye_over_h_surface=" << std::sqrt(emitted[1] / (emitted[0] * s.charge * s.charge)) * sums[4] / sums[3] << '\n';
    if (s.density > 0 && temperature > 0)
      out << prefix << "h_min_over_lambda_D="
          << mesh.hmin * std::sqrt(s.density * s.charge * s.charge / temperature) << '\n'
          << prefix << "self_field_over_sheath=" << self_field / sheath_field << '\n';
    else
      out << prefix << "h_min_over_lambda_D=undefined (zero density or temperature)\n"
          << prefix << "self_field_over_sheath=undefined (zero sheath scale)\n";
    if (thermal_ratio > .3 || drift * dt / mesh.hmin > .3)
      out << "WARNING: " << s.name << " speed * dt / h_min > 0.3; check timestep convergence.\n";
    if (s.density > 0 && expected < 1)
      out << "WARNING: " << s.name << " expected macro particles per smallest surface cell < 1.\n";
    if (sheath_field > 0 && self_field > .1 * sheath_field)
      out << "WARNING: " << s.name << " single-particle self field exceeds 10% of sheath scale.\n";
    if (std::max(heating, surface_heating) > .1)
      out << "WARNING: " << s.name << " particles that stay for the whole run may heat up numerically by "
          << std::lround(100 * std::max(heating, surface_heating)) << "%; use a smaller dt or more particles.\n";
    if (self_energy > .05)
      out << "WARNING: " << s.name << " self energy of one macro particle at the surface exceeds 5% of the temperature; use more particles.\n";
    if (emitted[0] > 0 && emitted[1] / (emitted[0] * s.charge * s.charge) < sums[3] / sums[4] * sums[3] / sums[4])
      out << "WARNING: " << s.name << " Debye length at the emitting surface is smaller than the surface cells.\n";
  }
  return out.str();
}
std::string validate_restart_options() {
  char *text = nullptr;
  PS_PETSC(PetscOptionsGetAll(nullptr, &text));
  const std::string cli = text ? text : "";
  std::istringstream input(text ? text : "");
  PS_PETSC(PetscFree(text));
  std::string token;
  std::ostringstream overrides;
  overrides << "restart_cli_options=" << cli << '\n';
  const std::set<std::string> diagnostic{"-surface_average_start", "-surface_average_reset_every",
      "-ema_tau", "-ema_start", "-ema_every",
      "-surface_flux_filter", "-surface_charging_factor", "-output", "-output_every", "-checkpoint_every", "-output_format", "-phase_every"};
  const std::set<std::string> frozen{"-n",
                                     "-mesh",
                                     "-mesh_state",
                                     "-mesh_only",
                                     "-write_mesh",
                                     "-surface_amplitude",
                                     "-grading",
                                     "-ppc",
                                     "-init_weight",
                                     "-photo_shadowing",
                                     "-photo_shadow_samples",
                                     "-density",
                                     "-seed",
                                     "-nspecies",
                                     "-ion_mass",
                                     "-ion_temperature",
                                     "-magnetic_field",
                                     "-epsilon",
                                     "-material_epsilon",
                                     "-dt",
                                     "-voltage_bottom",
                                     "-voltage_top",
                                     "-periodic",
                                     "-dielectric",
                                     "-free_space",
                                     "-neutralizing_background"};
  while (input >> token) {
    if (diagnostic.count(token)) {
      overrides << "restart_override " << token;
      char value[4096] = "";
      PS_PETSC(ps::OptionsGetString(nullptr, nullptr, token.c_str(), value, sizeof(value), nullptr));
      overrides << ' ' << value << '\n';
      continue;
    }
    ps::require(!frozen.count(token) && token.rfind("-species_", 0) != 0 &&
                    token.rfind("-surface_", 0) != 0 && token.rfind("-floating_", 0) != 0 &&
                    token.rfind("-reservoir_", 0) != 0 && token.rfind("-sheath_", 0) != 0 && token.rfind("-weight_", 0) != 0,
                "Restart restores mesh and physical parameters; remove override " + token);
  }
  return overrides.str();
}
} // namespace
int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  try {
    for (int i=1;i<argc;++i) {
      const std::string arg=argv[i];
      if (arg=="-help"||arg=="--help"||arg=="--version"||arg=="-version") {
        if (rank==0) {
          if(arg=="--version"||arg=="-version")std::cout << "talus " << TALUS_VERSION << '\n';
          else std::cout << ps::option_help(i+1<argc&&argv[i+1][0]!='-'?argv[i+1]:"");
        }
        return 0;
      }
    }
    ps::CaseArguments case_args(argc,argv);
    int option_argc=static_cast<int>(case_args.arguments.size());
    char **option_argv=case_args.pointers.data();
    if(PetscInitialize(&option_argc,&option_argv,nullptr,nullptr))return 1;
    case_args.apply();
    if(flag("-check_case")) {
      ps::require(case_args.active,"-check_case requires a case TOML");
      if(rank==0)std::cout<<case_args.config.json()<<'\n';
      PetscFinalize();return 0;
    }
    const bool allow_unused = flag("-allow_unused_options");
    PetscBool helping = PETSC_FALSE;
    PS_PETSC(ps::OptionsHasName(nullptr, nullptr, "-help", &helping));
    if (helping) {
      PetscFinalize();
      return 0;
    }
#if defined(PETSC_USE_DEBUG)
    if (rank == 0)
      std::cerr << "Performance warning: linked PETSc is a debug build; see "
                   "docs/performance.md for an optimized build.\n";
#endif
    if (flag("-verify_case")) {
      ps::verify_case(PETSC_COMM_WORLD);PetscFinalize();return 0;
    }
    if (flag("-verify_physics")) {
      verification_options(allow_unused, true, false);
      ps::verify_physics(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_reservoirs")) {
      const auto directory = string_option("-verify_directory", "runs/reservoir-verification");
      verification_options(allow_unused, true, false);
      ps::verify_reservoirs(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_sheath")) {
      const auto directory = string_option("-verify_directory", "runs/sheath-verification");
      verification_options(allow_unused, true, false);
      ps::verify_sheath(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_floating")) {
      const auto directory = string_option("-verify_directory", "runs/floating-verification");
      verification_options(allow_unused, true, true);
      ps::verify_floating(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_shadowing")) {
      validate_unused_options(allow_unused);
      ps::verify_shadowing(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_defects")) {
      verification_options(allow_unused, true, true);
      ps::verify_defects(PETSC_COMM_WORLD);
      validate_unused_options(allow_unused);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_extensions")) {
      const auto directory = string_option("-verify_directory", "runs/extensions");
      verification_options(allow_unused, true, true);
      ps::verify_extensions(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_hybrid")) {
      verification_options(allow_unused, false, true);
      ps::verify_hybrid(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_exterior_dielectric")) {
      const auto coarse = string_option("-coarse_mesh", ""), fine = string_option("-fine_mesh", "");
      verification_options(allow_unused, false, true);
      ps::verify_exterior_dielectric(PETSC_COMM_WORLD, coarse, fine);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_io")) {
      const auto directory = string_option("-verify_directory", "runs/io");
      verification_options(allow_unused, true, false);
      ps::verify_state_io(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_averages")) {
      const auto directory = string_option("-verify_directory", "runs/averages");
      verification_options(allow_unused, true, false);
      ps::verify_averages(PETSC_COMM_WORLD, directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify_weights")) {
      const auto directory=string_option("-verify_directory","runs/weights");
      verification_options(allow_unused,true,false);
      ps::verify_weights(PETSC_COMM_WORLD,directory);
      PetscFinalize();
      return 0;
    }
    if (flag("-verify")) {
      string_option("-verify_directory", "runs/verification");
      const bool balance_only = flag("-verify_balance_only"), plasma_only = flag("-verify_plasma_only");
      ps::require(allow_unused || !(balance_only && plasma_only),
                  "-verify_balance_only ignores -verify_plasma_only; select one verification mode");
      verification_options(allow_unused, true, false);
      ps::verify(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    const std::string restart = string_option("-restart", "");
    ps::RunState run;
    std::string restart_overrides;
    if (!restart.empty()) {
      restart_overrides = validate_restart_options();
      run = ps::read_run_state(restart, PETSC_COMM_WORLD);
      run.physics.surface_charging_factor =
          real_option("-surface_charging_factor", run.physics.surface_charging_factor);
      run.physics.validate();
    }
    const int initial_step = run.step;
    const int particle_sort_every = int_option("-particle_sort_every", 0);
    ps::require(particle_sort_every >= 0, "-particle_sort_every must be nonnegative");
    ps::allow_vector_kernels(flag("-particle_simd", true));
    run.surface.average_start = real_option("-surface_average_start", run.surface.average_start);
    run.surface.reset_every = real_option("-surface_average_reset_every", run.surface.reset_every);
    run.surface.filter = flag("-surface_flux_filter", run.surface.filter);
    run.surface.validate();
    run.ema.tau = real_option("-ema_tau", run.ema.tau);
    run.ema.start = real_option("-ema_start", run.ema.start);
    run.ema.every = int_option("-ema_every", run.ema.every);
    run.ema.validate();
    const int n = int_option("-n", 8), steps = int_option("-steps", initial_step + 20),
              ppc = int_option("-ppc", 8), every = int_option("-output_every", 0),
              seed = int_option("-seed", 42), checkpoint_every = int_option("-checkpoint_every", 0),
              phase_every = int_option("-phase_every", 0);
    const double dt = real_option("-dt", run.dt), eps = real_option("-epsilon", run.epsilon),
                 amplitude = real_option("-surface_amplitude", .06),
                 grading = real_option("-grading", 1.5);
    const double density = real_option("-density", 1), mi = real_option("-ion_mass", 1836),
                 ti = real_option("-ion_temperature", .1);
    double bottom = real_option("-voltage_bottom", run.bottom),
           top = real_option("-voltage_top", run.top);
    ps::MeshOptions mesh_options;
    PetscInt periodic[3] = {0, 0, 0}, np = 3;
    PetscBool periodic_set = PETSC_FALSE;
    PS_PETSC(ps::OptionsGetIntArray(nullptr, nullptr, "-periodic", periodic, &np, &periodic_set));
    ps::require(!periodic_set || np == 3, "-periodic needs three flags");
    for (int d = 0; d < 3; ++d) {
      ps::require(periodic[d] == 0 || periodic[d] == 1, "Periodic flags must be 0 or 1");
      mesh_options.periodic[d] = static_cast<int>(periodic[d]);
    }
    ps::FieldOptions field_options = run.field;
    {
      std::array<PetscReal, ps::max_material> values{};
      PetscInt count = values.size();
      PetscBool set = PETSC_FALSE;
      PS_PETSC(ps::OptionsGetRealArray(nullptr, nullptr, "-material_epsilon", values.data(), &count, &set));
      if (set) field_options.material_epsilon.assign(values.begin(), values.begin() + count);
    }
    field_options.neutralizing_background =
        flag("-neutralizing_background", field_options.neutralizing_background);
    field_options.free_space = flag("-free_space", field_options.free_space);
    field_options.bem_max_faces = int_option("-bem_max_faces", field_options.bem_max_faces);
    field_options.bem_matrix_free = flag("-bem_matrix_free", field_options.bem_matrix_free);
    const bool dielectric = flag("-dielectric", true);
    const std::string input = string_option("-mesh", ""),
                      mesh_state = string_option("-mesh_state", ""),
                      output = string_option("-output", "runs/demo"),
                      meshout = string_option("-write_mesh", ""),
                      format = string_option("-output_format", "hdf5");
    ps::require(input.empty() || mesh_state.empty(), "Choose -mesh or -mesh_state");
    ps::require(mesh_state.empty() || (meshout.empty() && !flag("-mesh_only")),
                "HDF5 mesh reuse cannot be combined with Gmsh export");
    const bool case_mesh = case_args.active && case_args.config.generates_mesh() && input.empty() && mesh_state.empty() && restart.empty();
    const bool distributed_mesh = !case_mesh && restart.empty() && flag("-distributed_mesh", true) &&
                                  input.empty() && mesh_state.empty() && meshout.empty() &&
                                  !flag("-mesh_only");
    std::vector<std::string> ignored_options;
    if (!input.empty() || !mesh_state.empty())
      ignored_options = {"-n", "-surface_amplitude", "-grading", "-dielectric", "-distributed_mesh"};
    if (!field_options.free_space) {
      ignored_options.push_back("-bem_max_faces");
      ignored_options.push_back("-bem_matrix_free");
    } else if (field_options.bem_matrix_free)
      ignored_options.push_back("-bem_max_faces");
    // "none" also skips the final state (timing runs); -checkpoint_every still writes.
    ps::require(format == "hdf5" || format == "vtk" || format == "both" || format == "none",
                "-output_format must be hdf5, vtk, both or none");
    if (rank == 0)
      ps::require(!std::filesystem::exists(output + "/diagnostics.csv"),
                  "Output already contains a run; choose a new -output directory");
    ps::require(steps >= initial_step && checkpoint_every >= 0 && every >= 0 && phase_every >= 0 && seed >= 0 &&
                    dt > 0 && !output.empty(),
                "Invalid run options");
    ps::require(run.ema.tau == 0 || ps::ExponentialAverages::alpha(run.ema.every * dt, run.ema.tau) > 0,
                "EMA alpha underflow; reduce -ema_tau or increase -ema_every");
    ps::BalanceOptions balance;
    balance.initial = flag("-balance_initial", true);
    balance.every = int_option("-balance_every", balance.every);
    balance.cell_weight = real_option("-balance_cell_weight", balance.cell_weight);
    balance.particle_weight = real_option("-balance_particle_weight", balance.particle_weight);
    balance.walk_weight = real_option("-balance_walk_weight", balance.walk_weight);
    balance.threshold = real_option("-balance_threshold", balance.threshold);
    balance.min_improvement = real_option("-balance_min_improvement", balance.min_improvement);
    balance.validate();
    const int halo_layers = int_option("-halo_layers", 4);
    ps::require(halo_layers >= 0 && halo_layers <= 64, "-halo_layers must be in [0,64]");
    const auto physics =
        restart.empty() ? ps::read_physics(ppc, density, mi, ti, static_cast<std::uint64_t>(seed))
                        : run.physics;
    field_options.floating = physics.floating;
    for (const auto &body : physics.floating) mesh_options.floating_tags.push_back(body.first);
    std::set<int> inflow_tags;
    for (const auto &s : physics.species) inflow_tags.insert(s.inflow_tags.begin(), s.inflow_tags.end());
    mesh_options.reservoir_tags.assign(inflow_tags.begin(), inflow_tags.end());
    field_options.reservoir_tags = mesh_options.reservoir_tags;
    for (const auto &entry : physics.reservoirs) {
      const auto &r = entry.second;
      ps::require(!r.density_matched || r.tau >= 10 * dt,
                  "Density-matched reservoir requires tau >= 10*dt");
      if (!r.potential) continue;
      field_options.reservoir_potential[entry.first] = *r.potential;
      if (entry.first == 10 || entry.first == 11) {
        const auto option = entry.first == 10 ? "-voltage_bottom" : "-voltage_top";
        auto &voltage = entry.first == 10 ? bottom : top;
        PetscBool set = PETSC_FALSE;
        PS_PETSC(ps::OptionsHasName(nullptr, nullptr, option, &set));
        ps::require(!set || voltage == *r.potential,
                    std::string("Conflicting reservoir potential and ") + option);
        voltage = *r.potential;
      }
    }
    if (const int tag = physics.sheath_tag()) {
      PetscBool top_set = PETSC_FALSE, bottom_set = PETSC_FALSE;
      PS_PETSC(ps::OptionsHasName(nullptr, nullptr, "-voltage_top", &top_set));
      PS_PETSC(ps::OptionsHasName(nullptr, nullptr, "-voltage_bottom", &bottom_set));
      ps::require(!(tag == 11 && top_set) && !(tag == 10 && bottom_set),
                  "The outer sheath sets the potential of its plane; remove the voltage of that surface");
      field_options.plane_tag = tag;
      field_options.reservoir_potential[tag] = 0; // replaced once the outer solution is known
    }
    run.dt = dt;
    run.epsilon = eps;
    run.bottom = bottom;
    run.top = top;
    run.field = field_options;
    double charge_density_scale = 0, plasma_frequency_squared = 0;
    for (const auto &species : physics.species) {
      charge_density_scale += std::abs(species.charge) * species.density;
      plasma_frequency_squared += species.charge * species.charge * species.density / species.mass;
    }
    double start = MPI_Wtime();
    ps::RawMesh raw;
    if (rank == 0 && restart.empty() && mesh_state.empty() && !distributed_mesh) {
      raw = !input.empty() ? ps::read_gmsh(input) : case_mesh ? case_args.config.make_mesh() : ps::make_slab(n, amplitude, grading, dielectric);
      case_args.config.mesh_sha256 = ps::mesh_digest(raw);
      case_args.config.mesh_hash_kind = "raw-mesh-v1";
      if (field_options.free_space)
        ps::mark_free_space_boundary(raw);
      if (!meshout.empty())
        ps::write_gmsh(raw, meshout);
    }
    if (flag("-mesh_only")) {
      const std::vector<std::string> unused{"-steps", "-ppc", "-output_every", "-seed",
          "-checkpoint_every", "-dt", "-epsilon", "-material_epsilon", "-density", "-ion_mass", "-ion_temperature",
          "-voltage_bottom", "-voltage_top", "-output", "-output_format", "-neutralizing_background",
          "-bem_max_faces", "-bem_matrix_free", "-periodic", "-distributed_mesh", "-nspecies",
          "-magnetic_field", "-surface_tags", "-init_weight", "-particle_sort_every", "-particle_simd", "-phase_every", "-halo_layers",
          "-photo_shadowing", "-photo_shadow_samples", "-floating_tags"};
      ignored_options.insert(ignored_options.end(), unused.begin(), unused.end());
      char *all_options = nullptr;
      PS_PETSC(PetscOptionsGetAll(nullptr, &all_options));
      std::istringstream names(all_options ? all_options : "");
      PS_PETSC(PetscFree(all_options));
      std::string name;
      while (names >> name)
        if (name.rfind("-species_", 0) == 0 || name.rfind("-balance_", 0) == 0 ||
            name.rfind("-floating_", 0) == 0 || name.rfind("-reservoir_", 0) == 0 || name.rfind("-weight_", 0) == 0 ||
            name.rfind("-sheath_", 0) == 0 ||
            (name.rfind("-surface_", 0) == 0 && name != "-surface_amplitude" && name != "-surface_tags"))
          ignored_options.push_back(name);
      validate_unused_options(allow_unused, ignored_options);
      MPI_Barrier(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    {
      auto mesh = !restart.empty()      ? ps::read_mesh_state(restart, PETSC_COMM_WORLD)
                  : !mesh_state.empty() ? ps::read_mesh_state(mesh_state, PETSC_COMM_WORLD)
                  : distributed_mesh
                      ? ps::distribute_slab(n, amplitude, grading, dielectric, PETSC_COMM_WORLD,
                                            mesh_options, field_options.free_space)
                      : ps::distribute(std::move(raw), PETSC_COMM_WORLD, mesh_options);
      if(distributed_mesh && restart.empty() && mesh_state.empty()) {
        case_args.config.mesh_sha256=ps::distributed_mesh_digest(mesh);
        case_args.config.mesh_hash_kind="distributed-cells-v1";
      }
      if (!mesh_state.empty()) {
        if (periodic_set)
          ps::require(mesh.options.periodic == mesh_options.periodic,
                      "-mesh_state keeps the saved periodic topology");
        if (field_options.free_space)
          ps::mark_free_space_boundary(mesh);
      }
      if (halo_layers != mesh.halo_layers) {
        mesh.halo_layers = halo_layers;
        mesh.refresh_walk_cells();
      }
      double local_plasma_volume = 0;
      for (const auto &cell : mesh.cells)
        if (cell.material == 1)
          local_plasma_volume += cell.volume;
      const double initial_charge_scale =
          1 + charge_density_scale * ps::global_sum(local_plasma_volume, mesh.comm);
      const double mesh_seconds = ps::global_max(MPI_Wtime() - start, mesh.comm);
      start = MPI_Wtime();
      field_options.warm_start = true;
      ps::Field field(
          mesh, eps,
          [bottom, top](const ps::Node &node) { return node.boundary == 10 ? bottom : top; },
          field_options);
      // KSPSetUp reads nested PC options before any initialization/advance can
      // fail. Keep unknown-option errors ahead of production computation.
      field.setup_solver();
      std::set<int> local_tags;
      for (const auto &c : mesh.cells)
        for (int tag : c.boundary)
          if (tag > 0) local_tags.insert(tag);
      std::map<int, bool> present;
      for (int tag : {10, 11}) present[tag] = ps::global_sum(local_tags.count(tag), mesh.comm) > 0;
      for (const auto &entry : physics.surfaces)
        present[entry.first] = ps::global_sum(local_tags.count(entry.first), mesh.comm) > 0;
      if (!present.at(10)) ignored_options.push_back("-voltage_bottom");
      if (!present.at(11)) ignored_options.push_back("-voltage_top");
      char *all_options = nullptr;
      PS_PETSC(PetscOptionsGetAll(nullptr, &all_options));
      std::istringstream option_names(all_options ? all_options : "");
      PS_PETSC(PetscFree(all_options));
      std::string option_name;
      while (option_names >> option_name)
        for (const auto &entry : physics.surfaces)
          if (!present.at(entry.first) &&
              option_name.rfind("-surface_" + std::to_string(entry.first) + "_", 0) == 0)
            ignored_options.push_back(option_name);
      validate_unused_options(allow_unused, ignored_options);
      ps::ParticleSet particles(mesh);
      particles.observables.options = run.surface;
      if (restart.empty()) {
        particles.initialize(physics);
        if (particles.sheath) particles.sheath->start();
      } else {
        particles.configure(physics);
        ps::restore_state(restart, particles, field);
        particles.observables.override_options(run.surface, initial_step * dt);
      }
      if (restart.empty())
        particles.averages.reset(mesh, particles.physics.species.size(), run.ema);
      else
        particles.averages.override_options(mesh, particles.physics.species.size(), run.ema,
                                            initial_step, initial_step * dt);
      const double q0 = restart.empty() ? particles.plasma_charge() + particles.surface_charge()
                                       : run.initial_charge;
      run.initial_charge = q0;
      run.physics = particles.physics;
      ps::BalanceResult initial_balance;
      // A resumed run keeps its saved partition, so that the same rank count
      // continues bit-identically.
      if (balance.initial && (restart.empty() || mesh.resized_partition))
        initial_balance = ps::rebalance(mesh, particles, field, balance, true);
      else
        initial_balance.before = initial_balance.after = ps::load_stats(mesh, particles, balance);
      particles.deposit(field);
      if (particles.sheath) field.set_plane_potential(particles.sheath->potential());
      // Preserve the checkpoint field exactly. Re-solving here perturbs the
      // warm-start trajectory and prevents bit-identical same-rank continuation.
      if (restart.empty()) field.solve();
      const auto resolution = numerical_report(mesh, particles.physics, dt, (steps - initial_step) * dt);
      const double setup_seconds = ps::global_max(MPI_Wtime() - start, mesh.comm);
      if (rank == 0)
        std::filesystem::create_directories(output);
      ps::LogFiles logs;
      std::ostream none(nullptr); // only rank 0 has logs
      std::ostream *diagnostic = &none, *balance_log = &none, *surface_log = &none, *reservoir_log = &none, *phase_log = &none, *sheath_log = &none, *spectrum_log = &none;
      std::uint64_t rebalances = initial_balance.changed ? 1 : 0;
      std::uint64_t moved_cells = initial_balance.moved_cells,
                    moved_particles = initial_balance.moved_particles;
      const auto log_balance = [&](int step, const ps::BalanceResult &result) {
        if (rank == 0) {
          *balance_log << step << ',' << result.changed << ',' << result.before.work_imbalance << ','
                      << result.after.work_imbalance << ',' << result.before.particle_imbalance
                      << ',' << result.after.particle_imbalance << ',' << result.moved_cells << ','
                      << result.moved_particles << ',' << result.seconds << '\n';
        }
      };
      if (rank == 0) {
        std::ofstream config(output + "/run_config.txt");
        ps::require(bool(config), "Cannot write run configuration");
        config << std::setprecision(17);
        config << restart_overrides;
        if (!restart.empty())
          config << "restart_average_effective_start=" << particles.observables.window_start << '\n'
                 << "restart_average_policy=changed settings discard old integrals; no past samples reconstructed\n";
        if (restart.empty())
          config << "input_mesh=" << input << "\nn=" << n << "\namplitude=" << amplitude
                 << "\ngrading=" << grading << "\ndielectric_generator=" << dielectric << '\n';
        config << "distributed_mesh=" << distributed_mesh << "\nmesh_state=" << mesh_state << '\n';
        config << "steps=" << steps << "\ndt=" << dt << "\nepsilon=" << eps
               << "\nmaterial_epsilon=";
        for (std::size_t i = 0; i < field_options.material_epsilon.size(); ++i)
          config << (i ? "," : "") << field_options.material_epsilon[i];
        config << "\nseed=" << particles.physics.seed
               << "\nrandom_algorithm=" << ps::random_algorithm << "\nphysics_options=physics.opts"
               << "\nvoltage_bottom=" << bottom << "\nvoltage_top=" << top
               << "\nperiodic=" << mesh.options.periodic[0] << ',' << mesh.options.periodic[1]
               << ',' << mesh.options.periodic[2] << "\nrestart=" << restart
               << "\ninitial_step=" << initial_step << "\noutput_format=" << format
               << "\ncheckpoint_every=" << checkpoint_every << "\nphase_every=" << phase_every
               << "\nsurface_average_start=" << run.surface.average_start
               << "\nsurface_average_reset_every=" << run.surface.reset_every
               << "\nsurface_flux_filter=" << run.surface.filter
               << "\nema_tau=" << run.ema.tau << "\nema_start=" << run.ema.start
               << "\nema_every=" << run.ema.every
               << "\nema_effective_start=" << particles.averages.effective_start
               << "\nneutralizing_background=" << field_options.neutralizing_background
               << "\nfree_space=" << field_options.free_space
               << "\nbem_matrix_free=" << field_options.bem_matrix_free << "\nranks=" << mesh.size
               << "\nthreads=" << ps::thread_count() << "\nmpi_thread_level=" << runtime.provided
               << "\nbalance_initial=" << balance.initial << "\nbalance_every=" << balance.every
               << "\nbalance_cell_weight=" << balance.cell_weight
               << "\nbalance_particle_weight=" << balance.particle_weight
               << "\nbalance_walk_weight=" << balance.walk_weight
               << "\nbalance_threshold=" << balance.threshold << "\nhalo_layers=" << mesh.halo_layers
               << "\nbalance_min_improvement=" << balance.min_improvement << '\n';
        config << "particle_sort_every=" << particle_sort_every << "\nparticle_kernels=" << ps::kernel_name() << '\n';
        config << resolution;
        config.close();
        ps::require(bool(config), "Run configuration write failed");
        std::ofstream physics_config(output + "/physics.opts");
        physics_config << particles.physics.options();
        physics_config.close();
        // Persist actual species defaults and automatic macro weights as read by the run.
        std::istringstream resolved_physics(particles.physics.options());
        std::string resolved_line;
        while(std::getline(resolved_physics,resolved_line)) {
          const auto space=resolved_line.find(' ');
          if(space!=std::string::npos)ps::observed_options()[resolved_line.substr(0,space)]=resolved_line.substr(space+1);
        }
        case_args.write_resolved(output, !input.empty()?input:!mesh_state.empty()?mesh_state:restart);
        ps::require(bool(physics_config), "Physics configuration write failed");
        diagnostic = &logs.open(output + "/diagnostics.csv");
        if (!particles.reservoir_feedback.empty()) {
          reservoir_log = &logs.open(output + "/reservoir.csv");
          *reservoir_log << std::setprecision(17)
                        << "step,time,tag,species,updates,sample_time,measured_density,target_density,log_scale,flux_scale,layer_volume,saturated\n";
        }
        if (particles.sheath) {
          sheath_log = &logs.open(output + "/sheath.csv");
          spectrum_log = &logs.open(output + "/sheath_spectrum.csv");
          *sheath_log << std::setprecision(17);
          *spectrum_log << std::setprecision(17);
          particles.sheath->csv_header(*sheath_log);
          particles.sheath->spectrum_header(*spectrum_log);
          if (restart.empty()) particles.sheath->csv(*sheath_log, initial_step * dt);
          std::cout << "outer sheath: plane at height " << particles.sheath->height() << ", potential "
                    << particles.sheath->potential() << '\n';
        }
        if (phase_every > 0) {
          phase_log = &logs.open(output + "/phases.csv");
          *phase_log << "step,steps,ranks";
          for (int i = 0; i < ps::phase_count; ++i)
            *phase_log << ',' << ps::phase_name(i) << "_mean," << ps::phase_name(i) << "_max";
          *phase_log << '\n';
        }
        surface_log = &logs.open(output + "/surface.csv");
        *diagnostic << std::setprecision(17);
        *diagnostic << "step,time,particles,q_plasma,q_surface,q_electrode,charge_defect,kinetic_"
                      "energy,field_energy,absorbed_kinetic_energy,ksp_iterations,poisson_relative_"
                      "residual,solve_seconds,drift_seconds,q_external,external_energy,emitted_"
                      "energy,reflection_heat,q_background,surface_hops,surface_slides,sliding_heat";
        for (const auto &body : field.floating_charge)
          *diagnostic << ",floating_" << body.first << "_charge,floating_" << body.first << "_potential";
        *diagnostic << ",weight_splits,weight_children,weight_merges,weight_removed,weight_potential_change,weight_kinetic_change\n";
        balance_log = &logs.open(output + "/load_balance.csv");
        *balance_log << std::setprecision(17)
                    << "step,changed,work_before,work_after,particles_before,particles_after,"
                       "moved_cells,moved_particles,seconds\n";
        std::cout << "mesh: " << mesh.global_cells << " cells, " << mesh.global_nodes << " nodes, "
                  << mesh.size << " ranks; h_min=" << mesh.hmin << '\n';
        std::cout << "mesh_seconds=" << mesh_seconds << " setup_seconds=" << setup_seconds << '\n';
        std::cout << resolution;
        if (dt * std::sqrt(plasma_frequency_squared) > .2)
          std::cout << "Numerical resolution note: dt * omega_p > 0.2; run a timestep convergence "
                       "study.\n";
      }
      log_balance(initial_step, initial_balance);
      double total_solve = 0, total_drift = 0, total_balance = 0, total_advance = 0;
      double total_sort = 0, total_weight_control = 0;
      std::uint64_t weight_control_steps = 0;
      ps::phase_clock().start();
      const auto initial_rounds = particles.exchange_rounds;
      std::array<double, ps::phase_count> phase_mark{};
      for (int step = initial_step; step <= steps; ++step) {
        double solve_time = 0, drift_time = 0;
        std::array<double, 2> particle_diagnostics{};
        if (step > initial_step) {
          const double advance_start = MPI_Wtime();
          start = MPI_Wtime();
          particles.advance(field, dt, static_cast<std::uint64_t>(step));
          if (physics.weights.mode != "none" && step % physics.weights.every == 0) {
            total_weight_control += ps::global_max(particles.weight_control_seconds, mesh.comm);
            ++weight_control_steps;
          }
          if (particle_sort_every > 0 && step % particle_sort_every == 0) {
            const double sort_start = MPI_Wtime();
            particles.sort_by_cell();
            total_sort += ps::global_max(MPI_Wtime() - sort_start, mesh.comm);
          }
          drift_time = ps::global_max(MPI_Wtime() - start, mesh.comm);
          start = MPI_Wtime();
          const bool ema_update = particles.averages.due(step, step * dt);
          particles.deposit(field, ema_update ? &particles.averages.deposition : nullptr);
          field.solve();
          solve_time = ps::global_max(MPI_Wtime() - start, mesh.comm);
          particle_diagnostics = particles.finish_step(field);
          if (particles.sheath && particles.sheath->end_step(field, step, dt) && rank == 0) {
            particles.sheath->csv(*sheath_log, step * dt);
            particles.sheath->spectrum(*spectrum_log);
          }
          {
            const ps::PhaseScope scope(ps::Phase::sample);
            particles.observables.sample(field, particles, step * dt, dt);
            particles.averages.sample(field, particles, step, dt);
          }
          total_solve += solve_time;
          total_drift += drift_time;
          if (balance.every > 0 && step % balance.every == 0 && step < steps) {
            const auto result = ps::rebalance(mesh, particles, field, balance);
            total_balance += result.seconds;
            rebalances += result.changed ? 1 : 0;
            moved_cells += result.moved_cells;
            moved_particles += result.moved_particles;
            log_balance(step, result);
          }
          total_advance += ps::global_max(MPI_Wtime() - advance_start, mesh.comm);
        }
        const ps::PhaseScope diagnostics_scope(ps::Phase::diagnostics);
        const double qp = step == initial_step ? particles.plasma_charge() : particle_diagnostics[0],
                     qs = particles.surface_charge(),
                     qe = ps::global_sum(particles.electrode_charge, mesh.comm),
                     q_external = ps::global_sum(particles.external_charge, mesh.comm);
        const double defect = qp + qs + qe - q_external - q0,
                     kinetic = step == initial_step ? particles.kinetic_energy() : particle_diagnostics[1],
                     energy = field.energy(),
                     absorbed = ps::global_sum(particles.absorbed_energy, mesh.comm);
        const auto count = particles.count();
        const double external_energy = ps::global_sum(particles.external_energy, mesh.comm),
                     emitted_energy = ps::global_sum(particles.emitted_energy, mesh.comm),
                     reflection_heat = ps::global_sum(particles.reflection_heat, mesh.comm);
        std::uint64_t hop_events[2]{particles.surface_hops, particles.surface_slides};
        MPI_Allreduce(MPI_IN_PLACE, hop_events, 2, MPI_UINT64_T, MPI_SUM, mesh.comm);
        const double sliding_heat = ps::global_sum(particles.sliding_heat, mesh.comm);
        std::uint64_t weight_counts[]{particles.weight_splits,particles.weight_children,particles.weight_merges,particles.weight_removed};
        MPI_Allreduce(MPI_IN_PLACE,weight_counts,4,MPI_UINT64_T,MPI_SUM,mesh.comm);
        const double weight_du=ps::global_sum(particles.weight_potential_change,mesh.comm),
                     weight_dk=ps::global_sum(particles.weight_kinetic_change,mesh.comm);
        const double charge_scale = initial_charge_scale + std::abs(qp) + std::abs(qs) +
                                    std::abs(qe) + std::abs(q_external) + std::abs(q0);
        ps::require(std::abs(defect) < 1e-10 * charge_scale,
                    "Particle/surface/electrode charge balance failed");
        ps::require(std::abs(field.load_sum() - qp - qs) < 1e-10 * charge_scale,
                    "Deposited charge mismatch");
        if (rank == 0) {
          *diagnostic << step << ',' << step * dt << ',' << count << ',' << qp << ',' << qs << ','
                     << qe << ',' << defect << ',' << kinetic << ',' << energy << ',' << absorbed
                     << ',' << field.iterations << ',' << field.relative_residual << ','
                     << solve_time << ',' << drift_time << ',' << q_external << ','
                     << external_energy << ',' << emitted_energy << ',' << reflection_heat << ','
                     << field.neutralizing_charge << ',' << hop_events[0] << ',' << hop_events[1]
                     << ',' << sliding_heat;
          for (const auto &body : field.floating_charge)
            *diagnostic << ',' << body.second << ',' << field.floating_potential.at(body.first);
          for(auto count:weight_counts) *diagnostic << ',' << count;
          *diagnostic << ',' << weight_du << ',' << weight_dk;
          *diagnostic << '\n';
          for (const auto &entry : particles.reservoir_feedback) {
            const auto [tag, si] = entry.first;
            const auto &state = entry.second;
            const auto &s = particles.physics.species[si];
            *reservoir_log << step << ',' << step * dt << ',' << tag << ',' << si << ','
                          << state.updates << ',' << (state.updates ? (step - 1) * dt : 0) << ','
                          << state.measured_density << ',' << s.inflow_target_density.value_or(s.inflow().density)
                          << ',' << state.log_scale << ',' << std::exp(state.log_scale) << ','
                          << particles.reservoir_layers.at(tag).volume << ','
                          << (std::abs(state.log_scale) >= std::log(particles.physics.reservoirs.at(tag).max_scale)) << '\n';
          }
        }
        const bool snapshot = step == steps || (every > 0 && step % every == 0);
        particles.observables.csv(mesh, *surface_log, step, step * dt, step == initial_step);
        const bool checkpoint =
            checkpoint_every > 0 && step > initial_step && step % checkpoint_every == 0;
        const ps::PhaseScope output_scope(ps::Phase::output);
        // The logs hold every step up to a state before the state is written.
        if (snapshot || checkpoint) logs.drain();
        else logs.commit();
        if (snapshot && (format == "vtk" || format == "both"))
          ps::write_output(mesh, field, particles, output, step);
        if ((snapshot && (format == "hdf5" || format == "both")) || checkpoint) {
          run.step = step;
          ps::write_state(mesh, field, particles, run, ps::step_file(output, "state", step));
        }
        if (phase_every > 0 && step > initial_step && (step - initial_step) % phase_every == 0) {
          // Seconds per step spent in the interval that ends here.
          ps::phase_clock().enter(ps::Phase::output);
          auto interval = ps::phase_clock().seconds;
          for (int i = 0; i < ps::phase_count; ++i) interval[i] = (interval[i] - phase_mark[i]) / phase_every;
          phase_mark = ps::phase_clock().seconds;
          auto interval_max = interval, interval_sum = interval;
          MPI_Reduce(interval.data(), interval_max.data(), ps::phase_count, MPI_DOUBLE, MPI_MAX, 0, mesh.comm);
          MPI_Reduce(interval.data(), interval_sum.data(), ps::phase_count, MPI_DOUBLE, MPI_SUM, 0, mesh.comm);
          if (rank == 0) {
            *phase_log << step << ',' << phase_every << ',' << mesh.size;
            for (int i = 0; i < ps::phase_count; ++i)
              *phase_log << ',' << interval_sum[i] / mesh.size << ',' << interval_max[i];
            *phase_log << '\n';
          }
        }
      }
      logs.drain();
      ps::phase_clock().stop();
      auto phase_max = ps::phase_clock().seconds, phase_sum = phase_max;
      MPI_Allreduce(MPI_IN_PLACE, phase_max.data(), ps::phase_count, MPI_DOUBLE, MPI_MAX, mesh.comm);
      MPI_Allreduce(MPI_IN_PLACE, phase_sum.data(), ps::phase_count, MPI_DOUBLE, MPI_SUM, mesh.comm);
      const double max_cells = ps::global_max(static_cast<double>(mesh.cells.size()), mesh.comm);
      const double max_halo = ps::global_max(static_cast<double>(mesh.halo_home.size()), mesh.comm);
      const double max_nodes = ps::global_max(static_cast<double>(mesh.nodes.size()), mesh.comm);
      const double max_particles =
          ps::global_max(static_cast<double>(particles.particles.size()), mesh.comm);
      const auto final_load = ps::load_stats(mesh, particles, balance);
      const double peak = ps::peak_rss_bytes(), max_peak = ps::global_max(peak, mesh.comm),
                   sum_peak = ps::global_sum(peak, mesh.comm);
      const double max_wall_records = ps::global_max(particles.peak_wall_records, mesh.comm);
      std::uint64_t local[9] = {particles.dielectric_hits, particles.electrode_hits,
                                particles.migrations,      particles.injected,
                                particles.emitted,         particles.escaped,
                                particles.reflected, particles.surface_hops, particles.surface_slides},
                    all[9]{};
      MPI_Allreduce(local, all, 9, MPI_UINT64_T, MPI_SUM, mesh.comm);
      if (rank == 0) {
        std::ofstream summary(output + "/summary.txt");
        ps::require(bool(summary), "Cannot write summary");
        summary << std::setprecision(17);
        summary << "ranks=" << mesh.size << "\ncells=" << mesh.global_cells
                << "\nthreads=" << ps::thread_count() << "\nmpi_thread_level=" << runtime.provided
                << "\nmax_rank_peak_rss_bytes=" << max_peak
                << "\nsum_rank_peak_rss_bytes=" << sum_peak << "\nnodes=" << mesh.global_nodes
                << "\nparticle_record_bytes=" << sizeof(ps::Particle)
                << "\nwall_record_bytes=" << sizeof(ps::ParticleWallState)
                << "\nmax_rank_wall_record_capacity=" << max_wall_records
                << "\nmax_halo_cells=" << max_halo << "\nmax_local_cells=" << max_cells << "\nmax_local_nodes=" << max_nodes
                << "\nmax_local_particles=" << max_particles << "\nmesh_seconds=" << mesh_seconds
                << "\nsetup_seconds=" << setup_seconds << "\nsolve_seconds=" << total_solve
                << "\ndrift_seconds=" << total_drift << "\nadvance_seconds=" << total_advance
                << "\nparticle_sort_seconds=" << total_sort
                << "\nweight_control_seconds=" << total_weight_control
                << "\nweight_control_steps=" << weight_control_steps
                << "\nweight_control_seconds_per_step="
                << (steps > initial_step ? total_weight_control / (steps - initial_step) : 0)
                << "\nweight_control_seconds_per_call="
                << (weight_control_steps ? total_weight_control / weight_control_steps : 0)
                << "\ninitial_balance_seconds=" << initial_balance.seconds
                << "\nbalance_seconds=" << total_balance << "\nrebalances=" << rebalances
                << "\nbalance_moved_cells=" << moved_cells
                << "\nbalance_moved_particles=" << moved_particles
                << "\ninitial_work_imbalance_before=" << initial_balance.before.work_imbalance
                << "\ninitial_work_imbalance_after=" << initial_balance.after.work_imbalance
                << "\ninitial_particle_imbalance_before="
                << initial_balance.before.particle_imbalance
                << "\ninitial_particle_imbalance_after=" << initial_balance.after.particle_imbalance
                << "\nfinal_work_imbalance=" << final_load.work_imbalance
                << "\nfinal_particle_imbalance=" << final_load.particle_imbalance
                << "\ndielectric_hits=" << all[0] << "\nelectrode_hits=" << all[1]
                << "\nmigrations=" << all[2] << "\ninjected=" << all[3] << "\nemitted=" << all[4]
                << "\nescaped=" << all[5] << "\nreflected=" << all[6]
                << "\nsurface_hops=" << all[7] << "\nsurface_slides=" << all[8]
                << "\nexchange_rounds=" << particles.exchange_rounds - initial_rounds << '\n';
        for (int i = 0; i < ps::phase_count; ++i)
          summary << "phase_" << ps::phase_name(i) << "_mean_seconds=" << phase_sum[i] / mesh.size
                  << "\nphase_" << ps::phase_name(i) << "_max_seconds=" << phase_max[i] << '\n';
        summary.close();
        ps::require(bool(summary), "Summary write failed");
        std::cout << "completed " << steps << " steps; dielectric_hits=" << all[0]
                  << " electrode_hits=" << all[1] << " migrations=" << all[2]
                  << " rebalances=" << rebalances << " work_imbalance=" << final_load.work_imbalance
                  << "; output=" << output << '\n';
      }
    }
    PetscFinalize();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    // Case files are read before PetscInitialize; PETSC_COMM_WORLD is null then.
    PetscBool petsc_ready = PETSC_FALSE;
    PetscInitialized(&petsc_ready);
    MPI_Abort(petsc_ready ? PETSC_COMM_WORLD : MPI_COMM_WORLD, 1);
    return 1;
  }
}
