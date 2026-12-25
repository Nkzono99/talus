#include "talus/state_io.hpp"
#include "state_file.hpp"
#include "talus/distributed.hpp"
#include "talus/exterior.hpp"
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <sstream>

namespace ps {
namespace {
std::vector<std::uint64_t> offsets(std::uint64_t count, const Mesh &m) {
  std::vector<std::uint64_t> sizes(m.size), result(m.size + 1);
  MPI_Allgather(&count, 1, MPI_UINT64_T, sizes.data(), 1, MPI_UINT64_T, m.comm);
  for (int r = 0; r < m.size; ++r)
    result[r + 1] = result[r] + sizes[r];
  return result;
}
Rows own_rows(const std::vector<std::uint64_t> &offsets, int rank) {
  return {offsets.back(), offsets[rank], offsets[rank + 1] - offsets[rank]};
}
// The rank whose range [offsets[r], offsets[r+1]) holds the row.
template <class T> int owner_of(const std::vector<T> &offsets, std::int64_t row) {
  return std::upper_bound(offsets.begin(), offsets.end(), row) - offsets.begin() - 1;
}
std::vector<std::uint64_t> partition(StateFile &file, const std::string &name, std::uint64_t total) {
  std::vector<std::uint64_t> saved;
  file.metadata(name, saved);
  require(!saved.empty() && saved.front() == 0 && saved.back() == total &&
              std::is_sorted(saved.begin(), saved.end()),
          "Invalid saved partition");
  if (saved.size() == static_cast<std::size_t>(file.size + 1))
    return saved;
  saved.resize(file.size + 1);
  for (int r = 0; r <= file.size; ++r)
    saved[r] = total * r / file.size;
  return saved;
}
void require_pcg_schema(const std::vector<int> &flags) {
  require(flags.size() == 6 && flags[0] == 2 && flags[1] >= 0,
          "Restart requires PCG64 checkpoint schema v2. SplitMix64 v1 states cannot preserve "
          "their random sequence under PCG64; use the previous binary to continue, or "
          "-mesh_state to reuse only the mesh for a new run.");
}
void random_metadata(StateFile &file) {
  std::string algorithm = random_algorithm;
  file.string("/configuration/random_algorithm", algorithm);
  require(algorithm == random_algorithm,
          "Unsupported checkpoint random algorithm or stream mapping");
}
void run_metadata(StateFile &file, RunState &state) {
  std::vector<int> integer{2,
                           state.step,
                           state.field.neutralizing_background,
                           state.field.free_space,
                           state.field.bem_max_faces,
                           state.field.bem_matrix_free};
  file.metadata("/run/schema_step_flags", integer);
  require_pcg_schema(integer);
  random_metadata(file);
  state.step = integer[1];
  state.field.neutralizing_background = integer[2];
  state.field.free_space = integer[3];
  state.field.bem_max_faces = integer[4];
  state.field.bem_matrix_free = integer[5];
  std::vector<double> real{state.dt,  state.epsilon,        state.bottom,
                           state.top, state.initial_charge, state.step * state.dt};
  file.metadata("/run/parameters", real);
  require(real.size() == 6 && real[0] > 0 && real[1] > 0, "Invalid state parameters");
  for (double x : real)
    require(is_finite(x), "Nonfinite checkpoint parameter");
  state.dt = real[0];
  state.epsilon = real[1];
  state.bottom = real[2];
  state.top = real[3];
  state.initial_charge = real[4];
  require(real[5] == state.step * state.dt, "Checkpoint time mismatch");
  // Absent when every dielectric shares /run/parameters[1], as in older states.
  if (file.writing ? !state.field.material_epsilon.empty()
                   : file.has("/run/material_epsilon"))
    file.metadata("/run/material_epsilon", state.field.material_epsilon);
  // Of volume tags 2, 3, ...; absent when no dielectric conducts.
  for (auto [name, list] : {std::pair{"/run/conductivity", &state.field.conductivity},
                            {"/run/surface_conductivity", &state.field.surface_conductivity}})
    if (file.writing ? std::any_of(list->begin(), list->end(), [](double x) { return x > 0; }) : file.has(name))
      file.metadata(name, *list);
  std::vector<std::uint64_t> seed{state.physics.seed};
  file.metadata("/configuration/seed", seed);
  require(seed.size() == 1, "Invalid seed dataset");
  std::string config = file.writing ? state.physics.options() : "";
  file.string("/configuration/physics_options", config);
  if (!file.writing) {
    // Old v2 states used volume-dependent initial weights. Preserve their meaning.
    if (config.find("-init_weight ") == std::string::npos)
      config += "-init_weight volume\n";
    // Legacy checkpoints predate optical shadows. Recompute with the new default.
    if (config.find("-photo_shadowing ") == std::string::npos)
      config += "-photo_shadowing true\n-photo_shadow_samples 65\n";
    PetscOptions options;
    PS_PETSC(PetscOptionsCreate(&options));
    // PETSc's string tokenizer separates on spaces, unlike its options-file reader.
    std::string tokens = config;
    std::replace(tokens.begin(), tokens.end(), '\n', ' ');
    PS_PETSC(PetscOptionsInsertString(options, tokens.c_str()));
    PS_PETSC(PetscOptionsPush(options));
    try {
      state.physics = read_physics(8, 1, 1836, .1, seed[0]);
    } catch (...) {
      PetscOptionsPop();
      PetscOptionsDestroy(&options);
      throw;
    }
    PS_PETSC(PetscOptionsPop());
    PS_PETSC(PetscOptionsDestroy(&options));
    require(state.physics.options() == config, "Physics checkpoint options did not round-trip");
  }
  state.field.floating = state.physics.floating;
  auto &reservoir_tags = state.field.reservoir_tags;
  for (const auto &s : state.physics.species)
    for (int tag : s.inflow_tags)
      if (std::find(reservoir_tags.begin(), reservoir_tags.end(), tag) == reservoir_tags.end())
        reservoir_tags.push_back(tag);
  for (const auto &entry : state.physics.reservoirs)
    if (entry.second.potential) state.field.reservoir_potential[entry.first] = *entry.second.potential;
  if (file.writing || file.has("/configuration/surface_options")) {
    std::vector<double> settings{state.surface.average_start, state.surface.reset_every,
                                  static_cast<double>(state.surface.filter)};
    file.metadata("/configuration/surface_options", settings);
    require(settings.size() == 3 && (settings[2] == 0 || settings[2] == 1),
            "Invalid surface observable options");
    state.surface = {settings[0], settings[1], settings[2] != 0};
    state.surface.validate();
  }
  if (file.writing || file.has("/configuration/ema_options")) {
    std::vector<double> settings{state.ema.tau, state.ema.start, static_cast<double>(state.ema.every)};
    file.metadata("/configuration/ema_options", settings);
    require(settings.size() == 3 && settings[2] >= 1 &&
                settings[2] <= std::numeric_limits<int>::max() && std::floor(settings[2]) == settings[2],
            "Invalid EMA checkpoint options");
    state.ema = {settings[0], settings[1], static_cast<int>(settings[2])};
    state.ema.validate();
  }
}
void complete(StateFile &file) {
  std::vector<int> flag{1};
  file.metadata("/run/complete", flag);
  require(flag.size() == 1 && flag[0] == 1, "Incomplete checkpoint");
}
PetscInt index(std::int64_t value) {
  require(value >= std::numeric_limits<PetscInt>::min() &&
              value <= std::numeric_limits<PetscInt>::max(),
          "State index exceeds PETSc integer width");
  return static_cast<PetscInt>(value);
}
template <class T> void ema_scalar(StateFile &f, const std::string &name, T &value) {
  std::vector<T> data{value};
  f.metadata("/averages/" + name, data);
  require(data.size() == 1, "Invalid EMA metadata: " + name);
  value = data[0];
}
void ema_metadata(StateFile &f, ExponentialAverages &a) {
  int schema = 1, ns = static_cast<int>(a.species_count);
  ema_scalar(f, "schema", schema);
  ema_scalar(f, "species_count", ns);
  require(schema == 1 && ns == static_cast<int>(a.species_count), "Unsupported EMA schema/species");
  ema_scalar(f, "tau", a.options.tau);
  ema_scalar(f, "start", a.options.start);
  ema_scalar(f, "every", a.options.every);
  ema_scalar(f, "W", a.weight);
  ema_scalar(f, "last_update_time", a.last_time);
  ema_scalar(f, "effective_start", a.effective_start);
  ema_scalar(f, "origin_step", a.origin_step);
  ema_scalar(f, "pending_time", a.pending_time);
  a.options.validate();
  require(a.enabled() && a.weight >= 0 && a.weight <= 1 && a.last_time >= 0 &&
              a.effective_start >= a.options.start && a.origin_step >= 0 && a.pending_time >= 0,
          "Invalid EMA checkpoint history");
}
void mesh_metadata(StateFile &f, Mesh &mesh) {
  std::vector<std::int64_t> dimensions{mesh.global_vertices,     mesh.global_nodes,
                                       mesh.global_cells,        mesh.options.periodic[0],
                                       mesh.options.periodic[1], mesh.options.periodic[2]};
  f.metadata("/configuration/mesh", dimensions);
  require(dimensions.size() == 6 && dimensions[0] > 0 && dimensions[1] > 0 &&
              dimensions[2] >= mesh.size,
          "Invalid mesh dimensions or too many restart ranks");
  mesh.global_vertices = index(dimensions[0]);
  mesh.global_nodes = index(dimensions[1]);
  mesh.global_cells = index(dimensions[2]);
  for (int d = 0; d < 3; ++d) {
    require(dimensions[3 + d] == 0 || dimensions[3 + d] == 1, "Invalid periodic flag");
    mesh.options.periodic[d] = dimensions[3 + d];
  }
  std::vector<double> geometry{mesh.lower[0], mesh.lower[1], mesh.lower[2], mesh.upper[0],
                               mesh.upper[1], mesh.upper[2], mesh.hmin};
  f.metadata("/configuration/bounds_hmin", geometry);
  require(geometry.size() == 7 && geometry[6] > 0, "Invalid geometry metadata");
  for (int d = 0; d < 3; ++d) {
    mesh.lower[d] = geometry[d];
    mesh.upper[d] = geometry[d + 3];
    require(mesh.upper[d] > mesh.lower[d], "Invalid mesh extent");
  }
  mesh.hmin = geometry[6];
}

// Each part of a checkpoint is written and read by a pair of functions. Weight control, the feedback of
// density-matched reservoirs and the outer sheath must be in the state exactly when the run has them.
// The averages are there only if they were on. The field diagnostics, the plasma load, the surface
// ledger and the trapped-particle ledger may be missing from states of older versions.
void write_field_diagnostics(StateFile &f, const Field &field) {
  std::vector<double> values{field.neutralizing_charge, field.relative_residual};
  std::vector<std::int64_t> iterations{field.iterations};
  f.metadata("/run/field_diagnostics", values);
  f.metadata("/run/field_iterations", iterations);
}
void read_field_diagnostics(StateFile &f, Field &field) {
  if (!f.has("/run/field_diagnostics")) return;
  std::vector<double> values;
  std::vector<std::int64_t> iterations;
  f.metadata("/run/field_diagnostics", values);
  f.metadata("/run/field_iterations", iterations);
  require(values.size() == 2 && values[1] >= 0 && iterations.size() == 1 && iterations[0] >= 0,
          "Invalid saved field diagnostics");
  field.neutralizing_charge = values[0];
  field.relative_residual = values[1];
  field.iterations = index(iterations[0]);
}
void write_exterior(StateFile &f, const Field &field) {
  if (!field.exterior) return;
  std::vector<std::uint64_t> faces;
  std::vector<double> flux;
  for (const auto &entry : field.exterior->solution_flux()) {
    faces.push_back(entry.first);
    flux.push_back(entry.second);
  }
  f.metadata("/run/exterior_faces", faces);
  f.metadata("/run/exterior_flux", flux);
}
// States of 0.4.0 and earlier lack it: the first solve starts from zero, and the energy of the
// restart itself misses the outside.
void read_exterior(StateFile &f, Field &field) {
  if (!field.exterior || !f.has("/run/exterior_flux")) return;
  std::vector<std::uint64_t> faces;
  std::vector<double> flux;
  f.metadata("/run/exterior_faces", faces);
  f.metadata("/run/exterior_flux", flux);
  require(faces.size() == flux.size(), "Invalid exterior checkpoint datasets");
  std::map<std::uint64_t, double> saved;
  for (std::size_t i = 0; i < faces.size(); ++i) {
    require(is_finite(flux[i]), "Nonfinite exterior checkpoint flux");
    saved.emplace(faces[i], flux[i]);
  }
  field.exterior->restore_flux(saved);
}
void write_weight_control(StateFile &f, const ParticleSet &p) {
  if (p.physics.weights.mode == "none") return;
  const auto comm = p.mesh.comm;
  std::vector<int> schema{1};
  std::vector<std::uint64_t> counts{p.weight_splits, p.weight_children, p.weight_merges, p.weight_removed};
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), 4, MPI_UINT64_T, MPI_SUM, comm);
  std::vector<double> changes{global_sum(p.weight_potential_change, comm), global_sum(p.weight_kinetic_change, comm)};
  f.metadata("/run/weight_schema", schema);
  f.metadata("/run/weight_counts", counts);
  f.metadata("/run/weight_energy_change", changes);
}
void read_weight_control(StateFile &f, ParticleSet &p) {
  const bool saved = f.has("/run/weight_schema");
  require(saved == (p.physics.weights.mode != "none"), "Missing/unexpected weight-control checkpoint state");
  if (!saved) return;
  std::vector<int> schema;
  std::vector<std::uint64_t> counts;
  std::vector<double> changes;
  f.metadata("/run/weight_schema", schema);
  f.metadata("/run/weight_counts", counts);
  f.metadata("/run/weight_energy_change", changes);
  require(schema == std::vector<int>{1} && counts.size() == 4 && changes.size() == 2,
          "Invalid weight-control checkpoint schema/dimensions");
  if (p.mesh.rank != 0) return;
  p.weight_splits = counts[0];
  p.weight_children = counts[1];
  p.weight_merges = counts[2];
  p.weight_removed = counts[3];
  p.weight_potential_change = changes[0];
  p.weight_kinetic_change = changes[1];
}
void write_reservoirs(StateFile &f, const ParticleSet &p) {
  if (p.reservoir_feedback.empty()) return;
  std::vector<int> schema{1}, keys;
  std::vector<double> values;
  std::vector<std::uint64_t> updates;
  for (const auto &[key, state] : p.reservoir_feedback) {
    keys.insert(keys.end(), {key.first, key.second});
    values.insert(values.end(), {state.log_scale, state.measured_density, p.reservoir_layers.at(key.first).volume});
    updates.push_back(state.updates);
  }
  f.metadata("/run/reservoir_schema", schema);
  f.metadata("/run/reservoir_keys", keys);
  f.metadata("/run/reservoir_values", values);
  f.metadata("/run/reservoir_updates", updates);
}
void read_reservoirs(StateFile &f, ParticleSet &p, int step) {
  const bool saved = f.has("/run/reservoir_schema");
  require(saved == !p.reservoir_feedback.empty(), "Missing/unexpected reservoir feedback checkpoint state");
  if (!saved) return;
  std::vector<int> schema, keys;
  std::vector<double> values;
  std::vector<std::uint64_t> updates;
  f.metadata("/run/reservoir_schema", schema);
  f.metadata("/run/reservoir_keys", keys);
  f.metadata("/run/reservoir_values", values);
  f.metadata("/run/reservoir_updates", updates);
  const auto count = p.reservoir_feedback.size();
  require(schema == std::vector<int>{1} && keys.size() == 2 * count && values.size() == 3 * count &&
              updates.size() == count,
          "Invalid reservoir feedback checkpoint dimensions/schema");
  std::size_t i = 0;
  for (auto &[key, state] : p.reservoir_feedback) {
    require(keys[2 * i] == key.first && keys[2 * i + 1] == key.second,
            "Reservoir feedback checkpoint tag/species mismatch");
    auto &layer = p.reservoir_layers.at(key.first);
    const double log_scale = values[3 * i], density = values[3 * i + 1], volume = values[3 * i + 2];
    require(std::abs(log_scale) <= std::log(p.physics.reservoirs.at(key.first).max_scale) && is_finite(density) &&
                density >= 0 && volume > 0 && std::abs(volume - layer.volume) <= 1e-12 * layer.volume &&
                updates[i] == static_cast<std::uint64_t>(step),
            "Invalid reservoir feedback checkpoint state");
    state = {log_scale, density, updates[i]};
    layer.volume = volume; // Retain the saved normalization across rank changes.
    ++i;
  }
}
void write_sheath(StateFile &f, const ParticleSet &p) {
  if (!p.sheath) return;
  auto saved = p.sheath->save();
  f.metadata("/run/sheath_counts", saved.counts);
  f.metadata("/run/sheath_values", saved.values);
  f.metadata("/run/sheath_window", saved.sums);
}
void read_sheath(StateFile &f, ParticleSet &p) {
  const bool exists = f.has("/run/sheath_counts");
  require(exists == bool(p.sheath), "Missing/unexpected outer sheath checkpoint state");
  if (!exists) return;
  OuterSheath::Saved saved;
  f.metadata("/run/sheath_counts", saved.counts);
  f.metadata("/run/sheath_values", saved.values);
  f.metadata("/run/sheath_window", saved.sums);
  p.sheath->restore(saved);
}
void write_floating(StateFile &f, const Field &field, const ParticleSet &p) {
  if (p.floating_charge.empty()) return;
  std::vector<int> tags;
  std::vector<double> charges, potentials;
  for (const auto &body : p.body_charges()) {
    tags.push_back(body.first);
    charges.push_back(body.second);
    potentials.push_back(field.floating_potential.at(body.first));
  }
  f.metadata("/run/floating_tags", tags);
  f.metadata("/run/floating_charge", charges);
  f.metadata("/run/floating_potential", potentials);
}
// After the potential, which the saved body potentials are compared with.
void read_floating(StateFile &f, Field &field, ParticleSet &p) {
  if (p.floating_charge.empty()) return;
  std::vector<int> tags;
  std::vector<double> charges, potentials;
  f.metadata("/run/floating_tags", tags);
  f.metadata("/run/floating_charge", charges);
  f.metadata("/run/floating_potential", potentials);
  require(tags.size() == p.floating_charge.size() && charges.size() == tags.size() &&
              potentials.size() == tags.size(),
          "Invalid floating checkpoint datasets");
  field.gather();
  std::size_t j = 0;
  for (auto &body : p.floating_charge) {
    require(tags[j] == body.first && is_finite(charges[j]) && is_finite(potentials[j]),
            "Invalid floating checkpoint tag/charge/potential");
    require(std::abs(field.floating_potential.at(body.first) - potentials[j]) <
                1e-11 * std::max(1., std::abs(potentials[j])),
            "Floating checkpoint potential mismatch");
    body.second = p.mesh.rank == 0 ? charges[j] : 0.;
    field.floating_charge[body.first] = charges[j++];
  }
}
// The charge totals in their two parts, electrode, external, then the floating bodies: the rounded
// values alone would continue with other last bits.
void write_charge_parts(StateFile &f, const ParticleSet &p) {
  std::vector<double> parts;
  const auto add = [&](const ChargeSum &sum) {
    parts.push_back(sum.high());
    parts.push_back(sum.low());
  };
  add(p.electrode_charge);
  add(p.external_charge);
  for (const auto &body : p.floating_charge) add(body.second);
  MPI_Allreduce(MPI_IN_PLACE, parts.data(), static_cast<int>(parts.size()), MPI_DOUBLE, MPI_SUM, p.mesh.comm);
  f.metadata("/run/charge_parts", parts);
}
// After the ledger and the floating bodies, whose rounded totals it refines. States of 0.4.0 and
// earlier hold only those.
void read_charge_parts(StateFile &f, ParticleSet &p) {
  if (!f.has("/run/charge_parts")) return;
  std::vector<double> parts;
  f.metadata("/run/charge_parts", parts);
  require(parts.size() == 4 + 2 * p.floating_charge.size() &&
              std::all_of(parts.begin(), parts.end(), [](double x) { return is_finite(x); }),
          "Invalid checkpoint charge totals");
  if (p.mesh.rank != 0) return;
  p.electrode_charge = {parts[0], parts[1]};
  p.external_charge = {parts[2], parts[3]};
  std::size_t j = 4;
  for (auto &body : p.floating_charge) {
    body.second = {parts[j], parts[j + 1]};
    j += 2;
  }
}
void write_ledgers(StateFile &f, const ParticleSet &p) {
  const auto comm = p.mesh.comm;
  std::vector<double> ledger{p.electrode_charge, p.absorbed_energy, p.external_charge,
                             p.external_energy,  p.emitted_energy,  p.reflection_heat};
  MPI_Allreduce(MPI_IN_PLACE, ledger.data(), ledger.size(), MPI_DOUBLE, MPI_SUM, comm);
  f.metadata("/run/ledger", ledger);
  std::vector<std::uint64_t> events{p.dielectric_hits, p.electrode_hits, p.migrations, p.injected,
                                    p.emitted,         p.escaped,        p.reflected};
  MPI_Allreduce(MPI_IN_PLACE, events.data(), events.size(), MPI_UINT64_T, MPI_SUM, comm);
  f.metadata("/run/events", events);
  std::vector<double> trapped_ledger{global_sum(p.sliding_heat, comm)};
  std::vector<std::uint64_t> trapped_events{p.surface_hops, p.surface_slides};
  MPI_Allreduce(MPI_IN_PLACE, trapped_events.data(), 2, MPI_UINT64_T, MPI_SUM, comm);
  f.metadata("/run/trapped_ledger", trapped_ledger);
  f.metadata("/run/trapped_events", trapped_events);
}
// Rank 0 takes over the global sums; the other ranks start from zero.
void read_ledgers(StateFile &f, ParticleSet &p) {
  std::vector<double> ledger;
  f.metadata("/run/ledger", ledger);
  std::vector<std::uint64_t> events;
  f.metadata("/run/events", events);
  require(ledger.size() == 6 && events.size() == 7, "Invalid checkpoint ledger");
  if (p.mesh.rank != 0) {
    std::fill(ledger.begin(), ledger.end(), 0);
    std::fill(events.begin(), events.end(), 0);
  }
  p.electrode_charge = ledger[0];
  p.absorbed_energy = ledger[1];
  p.external_charge = ledger[2];
  p.external_energy = ledger[3];
  p.emitted_energy = ledger[4];
  p.reflection_heat = ledger[5];
  p.dielectric_hits = events[0];
  p.electrode_hits = events[1];
  p.migrations = events[2];
  p.injected = events[3];
  p.emitted = events[4];
  p.escaped = events[5];
  p.reflected = events[6];
  if (!f.has("/run/trapped_ledger")) return;
  std::vector<double> heat;
  std::vector<std::uint64_t> counts;
  f.metadata("/run/trapped_ledger", heat);
  f.metadata("/run/trapped_events", counts);
  require(heat.size() == 1 && counts.size() == 2, "Invalid trapped-particle ledger");
  p.sliding_heat = p.mesh.rank == 0 ? heat[0] : 0;
  p.surface_hops = p.mesh.rank == 0 ? counts[0] : 0;
  p.surface_slides = p.mesh.rank == 0 ? counts[1] : 0;
}

void write_cells(StateFile &f, const Rows &rows, const Field &field, const ParticleSet &p) {
  const auto &cells = p.mesh.cells;
  const auto corners = rows.times(4);
  f.write<std::int64_t>("/cells/id", rows, [&](auto i) { return cells[i].id; });
  f.write<std::int64_t>("/cells/vertex", rows, 4, [&](auto i, auto j) { return cells[i].vertex[j]; });
  f.write<std::int64_t>("/cells/field_dof", rows, 4, [&](auto i, auto j) { return cells[i].gid[j]; });
  f.write<std::int64_t>("/cells/neighbor", rows, 4, [&](auto i, auto j) { return cells[i].neighbor_order[j]; });
  f.write<std::int64_t>("/cells/connectivity", rows, 4, [&](auto i, auto j) { return 4 * (rows.first + i) + j; });
  f.write<int>("/cells/boundary", rows, 4, [&](auto i, auto j) { return cells[i].boundary[j]; });
  f.write<int>("/cells/node_boundary", rows, 4, [&](auto i, auto j) { return cells[i].node_boundary[j]; });
  f.write<int>("/cells/material", rows, [&](auto i) { return cells[i].material; });
  f.write<double>("/cells/shift", rows, 12, [&](auto i, auto j) { return cells[i].neighbor_shift[j / 3][j % 3]; });
  f.write<double>("/cells/points", corners, 3, [&](auto i, auto j) { return cells[i / 4].x[i % 4][j]; });
  f.write<double>("/cells/potential", corners, [&](auto i) { return field.potential[cells[i / 4].node[i % 4]]; });
  f.write<double>("/cells/electric", rows, 3, [&](auto i, auto j) { return field.electric[i][j]; });
  f.write<double>("/cells/surface_load", rows, 16, [&](auto i, auto j) { return p.surface[i][j / 4][j % 4]; });
  f.write<double>("/cells/plasma_load", rows, 4, [&](auto i, auto j) { return field.plasma_load.at(i)[j]; });
  f.write<std::uint64_t>("/cells/birth_counter", rows, [&](auto i) { return p.birth_counter[i]; });
}
// The charges on the cells and the birth counters; read_mesh_state reads the rest.
void read_cell_charges(StateFile &f, const Rows &rows, Field &field, ParticleSet &p) {
  const auto surface = f.read<double>("/cells/surface_load", rows, 16);
  if (f.has("/cells/plasma_load")) {
    const auto load = f.read<double>("/cells/plasma_load", rows, 4);
    for (std::size_t ci = 0; ci < rows.count; ++ci)
      std::copy_n(load.begin() + 4 * ci, 4, field.plasma_load[ci].begin());
  }
  p.birth_counter = f.read<std::uint64_t>("/cells/birth_counter", rows);
  for (std::size_t i = 0; i < rows.count; ++i) {
    require(p.birth_counter[i] <= (std::uint64_t{1} << 32), "Invalid checkpoint birth counter");
    for (int face = 0; face < 4; ++face)
      for (int node = 0; node < 4; ++node) {
        const double value = surface[16 * i + 4 * face + node];
        require(is_finite(value), "Nonfinite surface charge");
        p.surface[i][face][node] = value;
      }
  }
}
void write_nodes(StateFile &f, const Rows &rows, const Field &field) {
  const auto &nodes = field.mesh.field_nodes;
  f.write<std::int64_t>("/nodes/vertex", rows, [&](auto i) { return nodes[i].vertex; });
  f.write<int>("/nodes/boundary", rows, [&](auto i) { return nodes[i].boundary; });
  f.write<double>("/nodes/position", rows, 3, [&](auto i, auto j) { return nodes[i].x[j]; });
  const double *phi;
  PS_PETSC(VecGetArrayRead(field.phi, &phi));
  f.write<double>("/nodes/potential", rows, [&](auto i) { return phi[i]; });
  PS_PETSC(VecRestoreArrayRead(field.phi, &phi));
  if (!field.conducted) return;
  const double *charge;
  PS_PETSC(VecGetArrayRead(field.conducted, &charge));
  f.write<double>("/nodes/conducted_charge", rows, [&](auto i) { return charge[i]; });
  PS_PETSC(VecRestoreArrayRead(field.conducted, &charge));
}
void read_nodes(StateFile &f, const Rows &rows, Field &field, ParticleSet &p) {
  const auto restore = [&](const char *name, Vec target) {
    const auto saved = f.read<double>(name, rows);
    for (double value : saved) require(is_finite(value), std::string("Nonfinite checkpoint values in ") + name);
    double *values;
    PS_PETSC(VecGetArray(target, &values));
    std::copy(saved.begin(), saved.end(), values);
    PS_PETSC(VecRestoreArray(target, &values));
  };
  restore("/nodes/potential", field.phi);
  field.restore_potential();
  require(f.has("/nodes/conducted_charge") == (field.conducted != nullptr),
          "The checkpoint and the run must agree on whether the dielectrics conduct");
  if (field.conducted) restore("/nodes/conducted_charge", field.conducted);
  p.conducted_charge = field.conducted_charge();
}
void write_particles(StateFile &f, const Rows &rows, const ParticleSet &p) {
  const auto &particles = p.particles;
  f.write<std::uint64_t>("/particles/id", rows, [&](auto i) { return particles[i].id; });
  f.write<std::uint64_t>("/particles/random_state", rows, 2,
                         [&](auto i, auto j) { return particles[i].random_state[j]; });
  f.write<std::int64_t>("/particles/cell", rows, [&](auto i) { return p.mesh.cells[particles[i].cell].order; });
  f.write<int>("/particles/species", rows, [&](auto i) { return particles[i].species; });
  f.write<double>("/particles/position", rows, 3, [&](auto i, auto j) { return particles[i].x[j]; });
  f.write<double>("/particles/velocity", rows, 3, [&](auto i, auto j) { return particles[i].v[j]; });
  f.write<double>("/particles/weight", rows, [&](auto i) { return particles[i].weight; });
  f.write<double>("/particles/charge", rows, [&](auto i) { return p.charge(particles[i]); });
  f.write<double>("/particles/mass", rows, [&](auto i) { return p.mass(particles[i]); });
}
// This rank's rows of the file, sorted by the rank that now owns their cells. The decoded columns
// are released on return, before the exchange allocates its buffers.
std::vector<std::vector<Particle>> read_particles(StateFile &f, const ParticleSet &p) {
  const auto &m = p.mesh;
  const auto rows = own_rows(partition(f, "/partition/particles", f.shape("/particles/id").at(0)), m.rank);
  const auto ids = f.read<std::uint64_t>("/particles/id", rows);
  const auto rng = f.read<std::uint64_t>("/particles/random_state", rows, 2);
  const auto cells = f.read<std::int64_t>("/particles/cell", rows);
  const auto species = f.read<int>("/particles/species", rows);
  const auto x = f.read<double>("/particles/position", rows, 3), v = f.read<double>("/particles/velocity", rows, 3),
             weight = f.read<double>("/particles/weight", rows), charge = f.read<double>("/particles/charge", rows),
             mass = f.read<double>("/particles/mass", rows);
  std::vector<std::size_t> counts(m.size);
  for (auto cell : cells) {
    require(cell >= 0 && cell < m.global_cells, "Invalid checkpoint particle owner/species");
    ++counts[owner_of(m.cell_offsets, cell)];
  }
  std::vector<std::vector<Particle>> outgoing(m.size);
  for (int r = 0; r < m.size; ++r) outgoing[r].reserve(counts[r]);
  for (std::size_t i = 0; i < rows.count; ++i) {
    require(species[i] >= 0 && species[i] < static_cast<int>(p.physics.species.size()),
            "Invalid checkpoint particle owner/species");
    const int owner = owner_of(m.cell_offsets, cells[i]);
    Particle particle;
    particle.id = ids[i];
    particle.random_state = {rng[2 * i], rng[2 * i + 1]};
    particle.cell = mpi_count(cells[i] - m.cell_offsets[owner]);
    particle.species = species[i];
    particle.weight = weight[i];
    const auto &model = p.physics.species[particle.species];
    require(particle.weight > 0 && is_finite(particle.weight) && charge[i] == model.charge && mass[i] == model.mass,
            "Invalid checkpoint particle properties");
    for (int d = 0; d < 3; ++d) {
      particle.x[d] = x[3 * i + d];
      particle.v[d] = v[3 * i + d];
      require(is_finite(particle.x[d]) && is_finite(particle.v[d]), "Nonfinite checkpoint particle");
    }
    outgoing[owner].push_back(particle);
  }
  return outgoing;
}
void require_particles_in_cells(const ParticleSet &p) {
  for (const auto &particle : p.particles) {
    const auto &c = p.mesh.cells.at(particle.cell);
    const auto w = c.barycentric(particle.x);
    require(c.material == 1 && *std::min_element(w.begin(), w.end()) >= -c.barycentric_tolerance(particle.x, 1e-8),
            "Checkpoint particle is outside its cell");
  }
}

// The four quantities of face_fields(), in its order.
constexpr const char *face_quantities[] = {"potential", "normal_electric_raw", "normal_electric_flux",
                                           "normal_electric_filtered"};
// The observable faces of this rank, as (cell, local face) in the order of the cells.
struct SurfaceRows {
  std::vector<std::pair<int, int>> faces;
  std::vector<std::uint64_t> cell_offset; // global row of the first face of each cell
  Rows rows;
};
SurfaceRows surface_rows(const Mesh &m) {
  SurfaceRows s;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci) {
    s.cell_offset.push_back(s.faces.size());
    for (int face = 0; face < 4; ++face)
      if (observable_face(m.cells[ci], face)) s.faces.emplace_back(ci, face);
  }
  s.rows = own_rows(offsets(s.faces.size(), m), m.rank);
  for (auto &offset : s.cell_offset) offset += s.rows.first;
  return s;
}
// The local node of the cell at corner 0, 1 or 2 of a face, which is opposite to node `face`.
int face_corner(int face, int corner) { return corner + (corner >= face ? 1 : 0); }
// Writes getter(cell, local face) for every observable face.
template <class T, class Getter>
void write_faces(StateFile &f, const std::string &name, const SurfaceRows &s, Getter getter) {
  f.write<T>(name, s.rows, [&](auto i) { return getter(s.faces[i].first, s.faces[i].second); });
}
// The same for a row of values: getter(cell, local face, column).
template <class T, class Getter>
void write_faces(StateFile &f, const std::string &name, const SurfaceRows &s, hsize_t width, Getter getter) {
  f.write<T>(name, s.rows, width, [&](auto i, auto j) { return getter(s.faces[i].first, s.faces[i].second, j); });
}
// The rows of `count` faces that belong to these cells.
Rows saved_faces(StateFile &f, const Rows &cells, std::size_t count) {
  const auto total = f.shape("/surface/id").at(0);
  const auto starts = f.read<std::uint64_t>("/cells/surface_offset", cells);
  return {total, starts.empty() ? total : starts.front(), count};
}
void write_surface(StateFile &f, const Rows &cell_rows, const SurfaceRows &s, const Field &field,
                   const ParticleSet &p) {
  const auto &cells = p.mesh.cells;
  const auto &observables = p.observables;
  const auto observable = [&](int ci, int face) -> const FaceObservable & {
    return observables.faces.at(surface_key(cells[ci], face));
  };
  auto cell_offset = s.cell_offset;
  f.array("/cells/surface_offset", cell_offset, cell_rows);
  const auto values = surface_fields(field, p, observables.options.filter);
  const auto corners = s.rows.times(3);
  write_faces<double>(f, "/surface/lit_fraction", s,
                      [&](int ci, int face) { return observable(ci, face).lit_fraction; });
  f.write<double>("/surface/points", corners, 3, [&](auto i, auto j) {
    const auto [ci, face] = s.faces[i / 3];
    return cells[ci].x[face_corner(face, i % 3)][j];
  });
  f.write<std::int64_t>("/surface/connectivity", s.rows, 3, [&](auto i, auto j) { return 3 * (s.rows.first + i) + j; });
  write_faces<int>(f, "/surface/tag", s, [&](int ci, int face) { return cells[ci].boundary[face]; });
  write_faces<double>(f, "/surface/charge", s, [&](int ci, int face) {
    return cells[ci].area(face) * face_sigma(p.mesh, values, ci, face);
  });
  write_faces<double>(f, "/surface/sigma", s, [&](int ci, int face) { return face_sigma(p.mesh, values, ci, face); });
  write_faces<double>(f, "/surface/normal_electric", s, [&](int ci, int face) {
    return -dot(field.electric[ci], cells[ci].outward(face));
  });
  write_faces<std::uint64_t>(f, "/surface/id", s, [&](int ci, int face) { return surface_key(cells[ci], face); });
  write_faces<std::int64_t>(f, "/surface/cell_id", s, [&](int ci, int) { return cells[ci].id; });
  write_faces<double>(f, "/surface/area", s, [&](int ci, int face) { return cells[ci].area(face); });
  const double duration = observables.duration;
  for (int k = 0; k < 4; ++k) {
    const auto name = std::string("/surface/") + face_quantities[k];
    write_faces<double>(f, name, s, [&](int ci, int face) { return face_fields(field, values, ci, face)[k]; });
    write_faces<double>(f, name + "_integral", s, [&](int ci, int face) { return observable(ci, face).integral[k]; });
    write_faces<double>(f, name + "_average", s, [&](int ci, int face) {
      return duration > 0 ? observable(ci, face).integral[k] / duration : 0.;
    });
  }
  f.write<std::int64_t>("/surface/node_dof", corners, [&](auto i) {
    const auto [ci, face] = s.faces[i / 3];
    return cells[ci].gid[face_corner(face, i % 3)];
  });
  const char *node_names[] = {"node_area", "node_normal_electric_flux", "node_normal_electric_filtered", "node_sigma"};
  const std::vector<double> *node_values[] = {&values.area, &values.flux, &values.filtered, &values.sigma};
  for (int k = 0; k < 4; ++k)
    f.write<double>(std::string("/surface/") + node_names[k], corners, [&](auto i) {
      const auto [ci, face] = s.faces[i / 3];
      const auto node = cells[ci].node[face_corner(face, i % 3)];
      if (field.options.floating.count(cells[ci].boundary[face])) {
        if (k == 0) return values.body_area[node];
        if (k == 3) return values.body_sigma[node];
      }
      return (*node_values[k])[node];
    });
  const auto ns = p.physics.species.size();
  const bool averaging = observables.options.average_start >= 0 && duration > 0;
  for (bool step : {false, true}) {
    const auto prefix = std::string("/surface/") + (step ? "step_" : "total_");
    write_faces<std::uint64_t>(f, prefix + "count", s, ns * surface_event_count, [&](int ci, int face, auto j) {
      const auto &ledger = observable(ci, face).species.at(j / surface_event_count);
      return (step ? ledger.step_count : ledger.count)[j % surface_event_count];
    });
    write_faces<double>(f, prefix + "charge", s, ns * surface_event_count, [&](int ci, int face, auto j) {
      const auto &ledger = observable(ci, face).species.at(j / surface_event_count);
      return (step ? ledger.step_charge : ledger.charge)[j % surface_event_count];
    });
  }
  for (bool emitted : {false, true}) {
    const std::string prefix = std::string("/surface/") + (emitted ? "emitted" : "absorbed");
    const auto charge = [&](int ci, int face, std::size_t si) {
      const auto &ledger = observable(ci, face).species.at(si);
      return emitted ? ledger.emitted : ledger.absorbed;
    };
    write_faces<double>(f, prefix + "_charge", s, ns, charge);
    write_faces<double>(f, prefix + "_current_average", s, ns, [&](int ci, int face, auto si) {
      return averaging ? charge(ci, face, si) / duration : 0.;
    });
  }
  std::vector<int> average_valid{averaging};
  f.metadata("/surface/average_valid", average_valid);
  std::vector<double> window{observables.window_start, duration, observables.last_time};
  f.metadata("/surface/window", window);
  std::vector<int> schema{1, static_cast<int>(ns), surface_event_count, observables.history_complete};
  f.metadata("/surface/schema", schema);
}
void read_surface(StateFile &f, const Rows &cells, ParticleSet &p) {
  auto &observables = p.observables;
  if (!f.has("/surface/schema")) { // an older state without a surface ledger
    std::vector<double> parameters;
    f.metadata("/run/parameters", parameters);
    require(parameters.size() == 6, "Invalid legacy run parameters");
    observables.window_start = observables.last_time = parameters[5];
    observables.history_complete = false;
    return;
  }
  const auto ns = p.physics.species.size();
  std::vector<int> schema;
  f.metadata("/surface/schema", schema);
  require(schema.size() == 4 && schema[0] == 1 && schema[1] == static_cast<int>(ns) &&
              schema[2] == surface_event_count && (schema[3] == 0 || schema[3] == 1),
          "Unsupported surface ledger schema");
  observables.history_complete = schema[3];
  std::vector<double> settings, window;
  f.metadata("/configuration/surface_options", settings);
  require(settings.size() == 3 && (settings[2] == 0 || settings[2] == 1), "Invalid surface options");
  observables.options = {settings[0], settings[1], settings[2] != 0};
  observables.options.validate();
  f.metadata("/surface/window", window);
  require(window.size() == 3 && window[0] >= 0 && window[1] >= 0 && window[2] >= 0,
          "Invalid surface averaging window");
  observables.window_start = window[0];
  observables.duration = window[1];
  observables.last_time = window[2];
  const auto rows = saved_faces(f, cells, observables.faces.size());
  const auto keys = f.read<std::uint64_t>("/surface/id", rows);
  std::vector<FaceObservable *> faces;
  for (auto &entry : observables.faces) {
    require(entry.first == keys.at(faces.size()), "Surface checkpoint topology mismatch");
    faces.push_back(&entry.second);
  }
  for (bool step : {false, true}) {
    const auto prefix = std::string("/surface/") + (step ? "step_" : "total_");
    const auto counts = f.read<std::uint64_t>(prefix + "count", rows, ns * surface_event_count);
    const auto charges = f.read<double>(prefix + "charge", rows, ns * surface_event_count);
    for (std::size_t i = 0; i < faces.size(); ++i)
      for (std::size_t si = 0; si < ns; ++si)
        for (int k = 0; k < surface_event_count; ++k) {
          auto &ledger = faces[i]->species[si];
          const auto j = (i * ns + si) * surface_event_count + k;
          (step ? ledger.step_count : ledger.count)[k] = counts[j];
          (step ? ledger.step_charge : ledger.charge)[k] = charges[j];
        }
  }
  const auto absorbed = f.read<double>("/surface/absorbed_charge", rows, ns);
  const auto emitted = f.read<double>("/surface/emitted_charge", rows, ns);
  for (std::size_t i = 0; i < faces.size(); ++i)
    for (std::size_t si = 0; si < ns; ++si) {
      faces[i]->species[si].absorbed = absorbed[i * ns + si];
      faces[i]->species[si].emitted = emitted[i * ns + si];
    }
  for (int k = 0; k < 4; ++k) {
    const auto integrals = f.read<double>(std::string("/surface/") + face_quantities[k] + "_integral", rows);
    for (std::size_t i = 0; i < faces.size(); ++i) faces[i]->integral[k] = integrals[i];
  }
}
void write_averages(StateFile &f, const Rows &cell_rows, const Rows &node_rows, const SurfaceRows &s,
                    const Field &field, const ParticleSet &p) {
  const auto &a = p.averages;
  if (!a.enabled()) return;
  const auto &cells = p.mesh.cells;
  const auto ns = p.physics.species.size(), width = a.cell_width();
  f.group("/averages");
  // Only scalar state is copied; arrays remain rank-local hyperslabs.
  ExponentialAverages metadata;
  metadata.options = a.options;
  metadata.species_count = ns;
  metadata.weight = a.weight;
  metadata.last_time = a.last_time;
  metadata.effective_start = a.effective_start;
  metadata.origin_step = a.origin_step;
  metadata.pending_time = a.pending_time;
  ema_metadata(f, metadata);
  f.write<double>("/averages/potential_sum", node_rows, [&](auto i) { return a.potential.at(i); });
  f.write<double>("/averages/potential", node_rows, [&](auto i) { return a.corrected(a.potential.at(i)); });
  const auto phi = a.local_potential(field);
  f.write<double>("/averages/cell_potential", cell_rows.times(4),
                  [&](auto i) { return phi[cells[i / 4].node[i % 4]]; });
  f.write<double>("/averages/cell_sums", cell_rows, width, [&](auto i, auto j) { return a.cells.at(i * width + j); });
  f.write<double>("/averages/electric", cell_rows, 3,
                  [&](auto i, auto j) { return a.corrected(a.cells[i * width + j]); });
  // The moments of a species, (n, n v, n v^2), follow the electric field in a cell's row.
  const auto moments = [&](std::size_t i, std::size_t si) { return a.cells.data() + i * width + 3 + 7 * si; };
  f.write<double>("/averages/density", cell_rows, ns, [&](auto i, auto si) { return a.corrected(*moments(i, si)); });
  f.write<double>("/averages/velocity", cell_rows, 3 * ns,
                  [&](auto i, auto j) { return ExponentialAverages::velocity(moments(i, j / 3), j % 3); });
  f.write<double>("/averages/temperature", cell_rows, 3 * ns, [&](auto i, auto j) {
    return ExponentialAverages::temperature(moments(i, j / 3), j % 3, p.physics.species[j / 3].mass);
  });
  const auto sums = [&](int ci, int face) -> const std::vector<double> & {
    return a.faces.at(surface_key(cells[ci], face));
  };
  write_faces<double>(f, "/averages/face_sums", s, a.face_width(),
                      [&](int ci, int face, auto j) { return sums(ci, face)[j]; });
  write_faces<double>(f, "/averages/sigma", s, [&](int ci, int face) { return a.corrected(sums(ci, face)[0]); });
  write_faces<double>(f, "/averages/normal_electric_flux", s,
                      [&](int ci, int face) { return a.corrected(sums(ci, face)[1]); });
  write_faces<double>(f, "/averages/absorbed_flux", s, ns,
                      [&](int ci, int face, auto si) { return a.corrected(sums(ci, face)[2 + si]); });
  write_faces<double>(f, "/averages/emitted_flux", s, ns,
                      [&](int ci, int face, auto si) { return a.corrected(sums(ci, face)[2 + ns + si]); });
  write_faces<double>(f, "/averages/surface_potential", s, [&](int ci, int face) {
    double sum = 0;
    for (int j = 0; j < 4; ++j)
      if (j != face) sum += phi[cells[ci].node[j]] / 3;
    return sum;
  });
}
void read_averages(StateFile &f, const Rows &cells, const Rows &nodes, ParticleSet &p) {
  if (!f.has("/averages")) return;
  auto &a = p.averages;
  a.species_count = p.physics.species.size();
  ema_metadata(f, a);
  a.potential = f.read<double>("/averages/potential_sum", nodes);
  a.cells = f.read<double>("/averages/cell_sums", cells, a.cell_width());
  const auto rows = saved_faces(f, cells, p.observables.faces.size());
  const auto sums = f.read<double>("/averages/face_sums", rows, a.face_width());
  auto next = sums.begin();
  for (const auto &face : p.observables.faces) {
    a.faces[face.first].assign(next, next + a.face_width());
    next += a.face_width();
  }
}
} // namespace

std::string step_file(const std::string &directory, const std::string &prefix, int step) {
  std::ostringstream path;
  path << directory << '/' << prefix << '_' << std::setfill('0') << std::setw(8) << step << ".h5";
  return path.str();
}
RunState read_run_state(const std::string &path, MPI_Comm comm) try {
  require(std::filesystem::path(path).extension() != ".tmp",
          "Incomplete .tmp checkpoint cannot be resumed");
  StateFile file(path, comm, false);
  complete(file);
  RunState state;
  run_metadata(file, state);
  file.close();
  return state;
} catch (const std::exception &e) {
  io_abort(comm, std::string("read_run_state: ") + e.what());
} catch (...) {
  io_abort(comm, "read_run_state: unknown exception");
}
void write_state(const Mesh &m, const Field &field, const ParticleSet &p, const RunState &run,
                 const std::string &path) try {
  collective_local(m.comm, [&] {
    for (const auto &particle : p.particles)
      require(particle.remaining == 0 && particle.end_kick == 0,
              "Checkpoint requires a completed particle step");
    if (m.rank == 0) {
      const auto parent = std::filesystem::path(path).parent_path();
      if (!parent.empty())
        std::filesystem::create_directories(parent);
      require(!std::filesystem::exists(path),
              "Refusing to overwrite an existing HDF5 state: " + path);
    }
  });
  StateFile f(path + ".tmp", m.comm, true);
  RunState state = run;
  state.physics = p.physics;
  state.surface = p.observables.options;
  state.ema = p.averages.options;
  run_metadata(f, state);
  write_field_diagnostics(f, field);
  write_exterior(f, field);
  write_weight_control(f, p);
  write_reservoirs(f, p);
  write_sheath(f, p);
  write_floating(f, field, p);
  // Only tiny scalar metadata is copied here; cell/field/particle datasets stay distributed.
  Mesh metadata;
  metadata.size = m.size;
  metadata.global_vertices = m.global_vertices;
  metadata.global_nodes = m.global_nodes;
  metadata.global_cells = m.global_cells;
  metadata.options = m.options;
  metadata.lower = m.lower;
  metadata.upper = m.upper;
  metadata.hmin = m.hmin;
  mesh_metadata(f, metadata);
  auto cell_offsets = offsets(m.cells.size(), m), node_offsets = offsets(m.owned_nodes, m),
       particle_offsets = offsets(p.particles.size(), m);
  f.metadata("/partition/cells", cell_offsets);
  f.metadata("/partition/nodes", node_offsets);
  f.metadata("/partition/particles", particle_offsets);
  const auto cells = own_rows(cell_offsets, m.rank), nodes = own_rows(node_offsets, m.rank),
             particles = own_rows(particle_offsets, m.rank);
  require(nodes.count == m.field_nodes.size(), "Checkpoint requires the owned field nodes");
  for (std::size_t i = 0; i < m.cells.size(); ++i)
    require(m.cells[i].order == static_cast<PetscInt>(cells.first + i),
            "Checkpoint requires contiguous Morton cells");
  const auto surface = surface_rows(m);
  write_cells(f, cells, field, p);
  write_nodes(f, nodes, field);
  write_particles(f, particles, p);
  write_surface(f, cells, surface, field, p);
  write_averages(f, cells, nodes, surface, field, p);
  write_ledgers(f, p);
  write_charge_parts(f, p);
  complete(f);
  f.close();
  MPI_Barrier(m.comm);
  if (m.rank == 0) {
    std::filesystem::rename(path + ".tmp", path);
    write_xdmf(path, cells.total, surface.rows.total, particles.total, state.step * state.dt,
               p.averages.enabled() ? p.physics.species.size() : 0);
  }
  MPI_Barrier(m.comm);
} catch (const std::exception &e) {
  io_abort(m.comm, std::string("write_state: ") + e.what());
} catch (...) {
  io_abort(m.comm, "write_state: unknown exception");
}
Mesh read_mesh_state(const std::string &path, MPI_Comm comm) try {
  StateFile file(path, comm, false);
  complete(file);
  Mesh mesh;
  mesh.comm = comm;
  MPI_Comm_rank(comm, &mesh.rank);
  MPI_Comm_size(comm, &mesh.size);
  mesh_metadata(file, mesh);
  const auto cells = partition(file, "/partition/cells", mesh.global_cells),
             nodes = partition(file, "/partition/nodes", mesh.global_nodes);
  mesh.cell_offsets.assign(cells.begin(), cells.end());
  mesh.resized_partition = file.shape("/partition/cells").at(0) != static_cast<std::uint64_t>(mesh.size + 1);
  const auto rows = own_rows(cells, mesh.rank);
  mesh.cells.resize(rows.count);
  const auto id = file.read<std::int64_t>("/cells/id", rows);
  const auto vertex = file.read<std::int64_t>("/cells/vertex", rows, 4);
  const auto dof = file.read<std::int64_t>("/cells/field_dof", rows, 4);
  const auto neighbor = file.read<std::int64_t>("/cells/neighbor", rows, 4);
  const auto boundary = file.read<int>("/cells/boundary", rows, 4);
  const auto node_bc = file.read<int>("/cells/node_boundary", rows, 4);
  const auto material = file.read<int>("/cells/material", rows);
  const auto shift = file.read<double>("/cells/shift", rows, 12);
  const auto points = file.read<double>("/cells/points", rows.times(4), 3);
  for (std::size_t i = 0; i < rows.count; ++i) {
    auto &c = mesh.cells[i];
    c.order = index(rows.first + i);
    c.id = index(id[i]);
    c.material = material[i];
    require(c.id >= 0 && c.id < mesh.global_cells && valid_material(c.material),
            "Invalid checkpoint cell");
    for (int j = 0; j < 4; ++j) {
      c.vertex[j] = index(vertex[4 * i + j]);
      c.gid[j] = index(dof[4 * i + j]);
      c.boundary[j] = boundary[4 * i + j];
      c.node_boundary[j] = node_bc[4 * i + j];
      require(c.vertex[j] >= 0 && c.vertex[j] < mesh.global_vertices && c.gid[j] >= 0 &&
                  c.gid[j] < mesh.global_nodes,
              "Invalid checkpoint node");
      c.neighbor_order[j] = index(neighbor[4 * i + j]);
      require(c.neighbor_order[j] >= -1 && c.neighbor_order[j] < mesh.global_cells,
              "Invalid checkpoint neighbor");
      if (c.neighbor_order[j] < 0) {
        c.neighbor_rank[j] = -1;
        c.neighbor_cell[j] = -1;
      } else {
        const int owner = owner_of(cells, c.neighbor_order[j]);
        c.neighbor_rank[j] = owner;
        c.neighbor_cell[j] = mpi_count(c.neighbor_order[j] - cells[owner]);
      }
      for (int d = 0; d < 3; ++d) {
        c.x[j][d] = points[12 * i + 3 * j + d];
        c.neighbor_shift[j][d] = shift[12 * i + 3 * j + d];
        require(is_finite(c.x[j][d]) && is_finite(c.neighbor_shift[j][d]),
                "Nonfinite checkpoint geometry");
      }
    }
    c.geometry();
  }
  const auto node_rows = own_rows(nodes, mesh.rank);
  mesh.owned_nodes = index(node_rows.count);
  mesh.field_nodes.resize(node_rows.count);
  const auto node_vertex = file.read<std::int64_t>("/nodes/vertex", node_rows);
  const auto node_boundary = file.read<int>("/nodes/boundary", node_rows);
  const auto position = file.read<double>("/nodes/position", node_rows, 3);
  for (std::size_t i = 0; i < node_rows.count; ++i)
    mesh.field_nodes[i] = {index(node_rows.first + i),
                           {position[3 * i], position[3 * i + 1], position[3 * i + 2]},
                           node_boundary[i],
                           index(node_vertex[i])};
  mesh.refresh_local_nodes();
  file.close();
  return mesh;
} catch (const std::exception &e) {
  io_abort(comm, std::string("read_mesh_state: ") + e.what());
} catch (...) {
  io_abort(comm, "read_mesh_state: unknown exception");
}
void restore_state(const std::string &path, ParticleSet &p, Field &field) try {
  const auto &m = p.mesh;
  require(p.particles.empty(), "Restart requires an empty particle set");
  StateFile f(path, m.comm, false);
  complete(f);
  std::vector<int> flags;
  f.metadata("/run/schema_step_flags", flags);
  require_pcg_schema(flags);
  random_metadata(f);
  read_field_diagnostics(f, field);
  read_weight_control(f, p);
  read_reservoirs(f, p, flags.at(1));
  read_sheath(f, p);
  const Rows cells{static_cast<hsize_t>(m.global_cells), static_cast<hsize_t>(m.cell_offsets[m.rank]), m.cells.size()};
  read_cell_charges(f, cells, field, p);
  read_surface(f, cells, p);
  PetscInt node_first, node_last;
  PS_PETSC(VecGetOwnershipRange(field.phi, &node_first, &node_last));
  const Rows nodes{static_cast<hsize_t>(m.global_nodes), static_cast<hsize_t>(node_first),
                   static_cast<hsize_t>(node_last - node_first)};
  read_averages(f, cells, nodes, p);
  read_nodes(f, nodes, field, p);
  read_exterior(f, field);
  read_floating(f, field, p);
  p.particles = exchange_records(read_particles(f, p), m.comm);
  require_particles_in_cells(p);
  read_ledgers(f, p);
  read_charge_parts(f, p);
  f.close();
  field.gather();
} catch (const std::exception &e) {
  io_abort(p.mesh.comm, std::string("restore_state: ") + e.what());
} catch (...) {
  io_abort(p.mesh.comm, "restore_state: unknown exception");
}
} // namespace ps
