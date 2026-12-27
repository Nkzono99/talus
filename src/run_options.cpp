#include "run_options.hpp"
#include "talus/options.hpp"
#include "talus/particle_kernels.hpp"
#include <algorithm>
#include <filesystem>
#include <set>
#include <sstream>

namespace ps {
int int_option(const char *name, int value) {
  PetscInt x = value;
  PS_PETSC(OptionsGetInt(nullptr, nullptr, name, &x, nullptr));
  require(x >= std::numeric_limits<int>::min() && x <= std::numeric_limits<int>::max(),
          "Integer option out of range");
  return static_cast<int>(x);
}
double real_option(const char *name, double value) {
  PS_PETSC(OptionsGetReal(nullptr, nullptr, name, &value, nullptr));
  require(is_finite(value), std::string("Nonfinite option ") + name);
  return value;
}
std::string string_option(const char *name, const std::string &value) {
  char text[4096];
  PetscBool set = PETSC_FALSE;
  PS_PETSC(OptionsGetString(nullptr, nullptr, name, text, sizeof(text), &set));
  return observed_options()[name] = set ? text : value;
}
bool flag_option(const char *name, bool value) {
  PetscBool x = value ? PETSC_TRUE : PETSC_FALSE;
  PS_PETSC(OptionsGetBool(nullptr, nullptr, name, &x, nullptr));
  return x;
}
bool has_option(const char *name) {
  PetscBool set = PETSC_FALSE;
  PS_PETSC(OptionsHasName(nullptr, nullptr, name, &set));
  return set;
}
void validate_unused_options(bool allow, const std::vector<std::string> &ignored) {
  // PETSc consumes these reporting options in PetscFinalize, after our audit.
  // Register them without changing the database or suppressing that report.
  flag_option("-options_left");
  has_option("-options_view");
  PetscInt count = 0;
  char **names = nullptr, **values = nullptr;
  PS_PETSC(PetscOptionsLeftGet(nullptr, &count, &names, &values));
  std::ostringstream message;
  for (PetscInt i = 0; i < count; ++i)
    message << ' ' << (names[i][0] == '-' ? "" : "-") << names[i];
  PS_PETSC(PetscOptionsLeftRestore(nullptr, &count, &names, &values));
  for (const auto &name : ignored)
    if (has_option(name.c_str()))
      message << ' ' << name << " (ignored by selected mode)";
  if (!message.str().empty()) {
    const auto text = "Unused options at startup:" + message.str();
    require(allow, text + "; remove them or use -allow_unused_options true");
    PS_PETSC(PetscPrintf(PETSC_COMM_WORLD, "WARNING: %s\n", text.c_str()));
  }
}
namespace {
// The whole options database as one line of names and values.
std::string all_options() {
  char *text = nullptr;
  PS_PETSC(PetscOptionsGetAll(nullptr, &text));
  const std::string result = text ? text : "";
  PS_PETSC(PetscFree(text));
  return result;
}
std::vector<std::string> words(const std::string &text) {
  std::istringstream input(text);
  std::vector<std::string> result;
  for (std::string word; input >> word;) result.push_back(word);
  return result;
}
bool starts_with(const std::string &text, const std::string &prefix) { return text.rfind(prefix, 0) == 0; }
bool starts_with_any(const std::string &text, const std::vector<std::string> &prefixes) {
  return std::any_of(prefixes.begin(), prefixes.end(), [&](const auto &prefix) { return starts_with(text, prefix); });
}
// A restart may change diagnostics, output and numerics, not the mesh or the physics. Returns the
// changes as lines for run_config.txt.
std::string validate_restart_options() {
  static const std::set<std::string> diagnostic{
      "-surface_average_start", "-surface_average_reset_every", "-ema_tau", "-ema_start", "-ema_every",
      "-surface_flux_filter", "-surface_charging_factor", "-output", "-output_every", "-checkpoint_every",
      "-output_format", "-phase_every"};
  static const std::set<std::string> frozen{
      "-n", "-mesh", "-mesh_state", "-mesh_only", "-write_mesh", "-surface_amplitude", "-grading",
      "-ppc", "-init_weight", "-photo_shadowing", "-photo_shadow_samples", "-density", "-seed",
      "-nspecies", "-ion_mass", "-ion_temperature", "-magnetic_field", "-epsilon", "-material_epsilon",
      "-conductivity", "-material_conductivity", "-material_surface_conductivity", "-dt", "-voltage_bottom", "-voltage_top", "-periodic", "-dielectric", "-free_space",
      "-neutralizing_background"};
  static const std::vector<std::string> frozen_groups{"-species_", "-surface_", "-floating_",
                                                      "-reservoir_", "-sheath_", "-weight_"};
  const auto options = all_options();
  std::ostringstream overrides;
  overrides << "restart_cli_options=" << options << '\n';
  for (const auto &given : words(options)) {
    const auto word = lower_case(given); // as PETSc reads the names
    if (diagnostic.count(word)) {
      char value[4096] = "";
      PS_PETSC(OptionsGetString(nullptr, nullptr, word.c_str(), value, sizeof(value), nullptr));
      overrides << "restart_override " << word << ' ' << value << '\n';
      continue;
    }
    require(!frozen.count(word) && !starts_with_any(word, frozen_groups),
            "Restart restores mesh and physical parameters; remove override " + word);
  }
  return overrides.str();
}
void read_restart(RunOptions &o) {
  o.restart = string_option("-restart", "");
  if (!o.restarted()) return;
  o.restart_overrides = validate_restart_options();
  o.state = read_run_state(o.restart, PETSC_COMM_WORLD);
  auto &physics = o.state.physics;
  physics.surface_charging_factor = real_option("-surface_charging_factor", physics.surface_charging_factor);
  physics.validate();
}
void read_averages(RunState &state) {
  auto &surface = state.surface;
  surface.average_start = real_option("-surface_average_start", surface.average_start);
  surface.reset_every = real_option("-surface_average_reset_every", surface.reset_every);
  surface.filter = flag_option("-surface_flux_filter", surface.filter);
  surface.validate();
  auto &ema = state.ema;
  ema.tau = real_option("-ema_tau", ema.tau);
  ema.start = real_option("-ema_start", ema.start);
  ema.every = int_option("-ema_every", ema.every);
  ema.validate();
}
void read_periodic(RunOptions &o) {
  PetscInt periodic[3] = {0, 0, 0}, count = 3;
  PetscBool set = PETSC_FALSE;
  PS_PETSC(OptionsGetIntArray(nullptr, nullptr, "-periodic", periodic, &count, &set));
  o.periodic_set = set;
  require(!set || count == 3, "-periodic needs three flags");
  for (int d = 0; d < 3; ++d) {
    require(periodic[d] == 0 || periodic[d] == 1, "Periodic flags must be 0 or 1");
    o.mesh.periodic[d] = static_cast<int>(periodic[d]);
  }
}
std::vector<double> material_values(const char *option) {
  std::array<PetscReal, max_material> values{};
  PetscInt count = values.size();
  PetscBool set = PETSC_FALSE;
  PS_PETSC(OptionsGetRealArray(nullptr, nullptr, option, values.data(), &count, &set));
  return {values.begin(), values.begin() + (set ? count : 0)};
}
// The values of volume tags 2, 3, ...; stays empty for perfect insulators and on a restart.
void read_conductivity(std::vector<double> &list, const std::string &name, std::size_t materials) {
  const double common = real_option(("-" + name).c_str(), 0);
  auto own = material_values(("-material_" + name).c_str());
  require(own.empty() || own.size() == materials,
          "-material_" + name + " needs one value for each value of -material_epsilon");
  if (common == 0 && own.empty()) return;
  if (own.empty()) own.assign(materials, common);
  list = {common};
  list.insert(list.end(), own.begin(), own.end());
}
void read_field(FieldOptions &field) {
  if (auto values = material_values("-material_epsilon"); !values.empty()) field.material_epsilon = std::move(values);
  read_conductivity(field.conductivity, "conductivity", field.material_epsilon.size());
  read_conductivity(field.surface_conductivity, "surface_conductivity", field.material_epsilon.size());
  field.neutralizing_background = flag_option("-neutralizing_background", field.neutralizing_background);
  field.free_space = flag_option("-free_space", field.free_space);
  field.bem_max_faces = int_option("-bem_max_faces", field.bem_max_faces);
  field.bem_matrix_free = flag_option("-bem_matrix_free", field.bem_matrix_free);
}
void read_mesh_source(RunOptions &o, const CaseArguments &case_args) {
  o.mesh_file = string_option("-mesh", "");
  o.mesh_state = string_option("-mesh_state", "");
  o.write_mesh = string_option("-write_mesh", "");
  require(o.mesh_file.empty() || o.mesh_state.empty(), "Choose -mesh or -mesh_state");
  require(o.mesh_state.empty() || (o.write_mesh.empty() && !flag_option("-mesh_only")),
          "HDF5 mesh reuse cannot be combined with Gmsh export");
  const bool generated = o.mesh_file.empty() && o.mesh_state.empty() && !o.restarted();
  o.case_mesh = generated && case_args.active && case_args.config.generates_mesh();
  // With a case mesh or a restart, -distributed_mesh stays unread, so that the audit reports it.
  o.distributed_mesh = !o.case_mesh && !o.restarted() && flag_option("-distributed_mesh", true) &&
                       generated && o.write_mesh.empty() && !flag_option("-mesh_only");
  if (!o.mesh_file.empty() || !o.mesh_state.empty())
    o.ignored = {"-n", "-surface_amplitude", "-grading", "-dielectric", "-distributed_mesh"};
}
void read_balance(BalanceOptions &balance) {
  balance.initial = flag_option("-balance_initial", true);
  balance.every = int_option("-balance_every", balance.every);
  balance.measured = flag_option("-balance_measured", balance.measured);
  balance.cell_weight = real_option("-balance_cell_weight", balance.cell_weight);
  balance.particle_weight = real_option("-balance_particle_weight", balance.particle_weight);
  balance.walk_weight = real_option("-balance_walk_weight", balance.walk_weight);
  balance.threshold = real_option("-balance_threshold", balance.threshold);
  balance.min_improvement = real_option("-balance_min_improvement", balance.min_improvement);
  balance.validate();
}
// The potentials and tags that reservoirs, floating bodies and the outer sheath give to mesh and field.
void apply_boundaries(RunOptions &o) {
  auto &field = o.state.field;
  field.floating = o.physics.floating;
  for (const auto &body : o.physics.floating) o.mesh.floating_tags.push_back(body.first);
  std::set<int> inflow_tags;
  for (const auto &s : o.physics.species) inflow_tags.insert(s.inflow_tags.begin(), s.inflow_tags.end());
  o.mesh.reservoir_tags.assign(inflow_tags.begin(), inflow_tags.end());
  field.reservoir_tags = o.mesh.reservoir_tags;
  for (const auto &[tag, r] : o.physics.reservoirs) {
    require(!r.density_matched || r.tau >= 10 * o.state.dt, "Density-matched reservoir requires tau >= 10*dt");
    if (!r.potential) continue;
    field.reservoir_potential[tag] = *r.potential;
    if (tag == 10 || tag == 11) {
      const auto option = tag == 10 ? "-voltage_bottom" : "-voltage_top";
      auto &voltage = tag == 10 ? o.state.bottom : o.state.top;
      require(!has_option(option) || voltage == *r.potential,
              std::string("Conflicting reservoir potential and ") + option);
      voltage = *r.potential;
    }
  }
  if (const int tag = o.physics.sheath_tag()) {
    const bool top_set = has_option("-voltage_top"), bottom_set = has_option("-voltage_bottom");
    require(!(tag == 11 && top_set) && !(tag == 10 && bottom_set),
            "The outer sheath sets the potential of its plane; remove the voltage of that surface");
    field.plane_tag = tag;
    field.reservoir_potential[tag] = 0; // replaced once the outer solution is known
  }
}
} // namespace

RunOptions read_run_options(const CaseArguments &case_args) {
  RunOptions o;
  read_restart(o);
  auto &state = o.state;
  o.initial_step = state.step;
  o.particle_sort_every = int_option("-particle_sort_every", 0);
  require(o.particle_sort_every >= 0, "-particle_sort_every must be nonnegative");
  allow_vector_kernels(flag_option("-particle_simd", true));
  read_averages(state);
  o.n = int_option("-n", o.n);
  o.steps = int_option("-steps", o.initial_step + 20);
  const int ppc = int_option("-ppc", 8);
  o.output_every = int_option("-output_every", 0);
  const int seed = int_option("-seed", 42);
  o.checkpoint_every = int_option("-checkpoint_every", 0);
  o.phase_every = int_option("-phase_every", 0);
  state.dt = real_option("-dt", state.dt);
  state.epsilon = real_option("-epsilon", state.epsilon);
  o.amplitude = real_option("-surface_amplitude", o.amplitude);
  o.grading = real_option("-grading", o.grading);
  const double density = real_option("-density", 1), ion_mass = real_option("-ion_mass", 1836),
               ion_temperature = real_option("-ion_temperature", .1);
  state.bottom = real_option("-voltage_bottom", state.bottom);
  state.top = real_option("-voltage_top", state.top);
  read_periodic(o);
  read_field(state.field);
  o.dielectric = flag_option("-dielectric", true);
  o.output = string_option("-output", "runs/demo");
  o.format = string_option("-output_format", "hdf5");
  read_mesh_source(o, case_args);
  if (!state.field.free_space) {
    o.ignored.push_back("-bem_max_faces");
    o.ignored.push_back("-bem_matrix_free");
  } else if (state.field.bem_matrix_free)
    o.ignored.push_back("-bem_max_faces");
  // "none" also skips the final state (timing runs); -checkpoint_every still writes.
  require(o.format == "hdf5" || o.format == "vtk" || o.format == "both" || o.format == "none",
          "-output_format must be hdf5, vtk, both or none");
  int rank = 0;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  if (rank == 0)
    require(!std::filesystem::exists(o.output + "/diagnostics.csv"),
            "Output already contains a run; choose a new -output directory");
  require(o.steps >= o.initial_step && o.checkpoint_every >= 0 && o.output_every >= 0 && o.phase_every >= 0 &&
              seed >= 0 && state.dt > 0 && !o.output.empty(),
          "Invalid run options");
  require(state.ema.tau == 0 || ExponentialAverages::alpha(state.ema.every * state.dt, state.ema.tau) > 0,
          "EMA alpha underflow; reduce -ema_tau or increase -ema_every");
  read_balance(o.balance);
  o.halo_layers = int_option("-halo_layers", 4);
  require(o.halo_layers >= 0 && o.halo_layers <= 64, "-halo_layers must be in [0,64]");
  o.physics = o.restarted() ? state.physics
                            : read_physics(ppc, density, ion_mass, ion_temperature, static_cast<std::uint64_t>(seed));
  apply_boundaries(o);
  return o;
}
std::vector<std::string> mesh_only_ignored_options(const CaseArguments &case_args) {
  std::vector<std::string> ignored{
      "-steps", "-ppc", "-output_every", "-seed", "-checkpoint_every", "-dt", "-epsilon", "-material_epsilon",
      "-conductivity", "-material_conductivity", "-material_surface_conductivity",
      "-density", "-ion_mass", "-ion_temperature", "-voltage_bottom", "-voltage_top", "-output",
      "-output_format", "-neutralizing_background", "-bem_max_faces", "-bem_matrix_free", "-periodic",
      "-distributed_mesh", "-nspecies", "-magnetic_field", "-surface_tags", "-init_weight",
      "-particle_sort_every", "-particle_simd", "-phase_every", "-halo_layers", "-photo_shadowing",
      "-photo_shadow_samples", "-floating_tags", "-ema_tau", "-ema_start", "-ema_every"};
  for (const auto &given : words(all_options())) {
    const auto word = lower_case(given);
    if (starts_with_any(word, {"-species_", "-balance_", "-floating_", "-reservoir_", "-weight_", "-sheath_"}) ||
        (starts_with(word, "-surface_") && word != "-surface_amplitude" && word != "-surface_tags"))
      ignored.push_back(word);
  }
  for (const auto &entry : case_args.origins)
    if (starts_with(entry.second, "case:")) {
      has_option(entry.first.c_str());
      ignored.erase(std::remove(ignored.begin(), ignored.end(), entry.first), ignored.end());
    }
  return ignored;
}
std::vector<std::string> absent_surface_options(const Mesh &mesh, const Physics &physics) {
  std::set<int> local_tags;
  for (const auto &c : mesh.cells)
    for (int tag : c.boundary)
      if (tag > 0) local_tags.insert(tag);
  const auto absent = [&](int tag) { return global_sum(local_tags.count(tag), mesh.comm) == 0; };
  std::vector<std::string> ignored;
  if (absent(10)) ignored.push_back("-voltage_bottom");
  if (absent(11)) ignored.push_back("-voltage_top");
  std::vector<std::string> prefixes;
  for (const auto &surface : physics.surfaces)
    if (absent(surface.first)) prefixes.push_back("-surface_" + std::to_string(surface.first) + "_");
  for (const auto &word : words(all_options()))
    if (starts_with_any(word, prefixes)) ignored.push_back(word);
  return ignored;
}
} // namespace ps
