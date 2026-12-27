#include "talus/balance.hpp"
#include "talus/state_io.hpp"
#include <algorithm>
#include <iostream>
#include <map>

namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int good = ok, all;
  MPI_Allreduce(&good, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, "State I/O verification failed: " + message);
}
void advance(ParticleSet &p, Field &f, const RunState &state, int from, int to) {
  for (int step = from + 1; step <= to; ++step) {
    p.advance(f, state.dt, step);
    p.deposit(f);
    f.solve();
    p.finish_step(f);
    p.observables.sample(f, p, step * state.dt, state.dt);
    std::array<double, surface_event_count> charges{};
    std::array<std::uint64_t, surface_event_count> counts{};
    for (const auto &events : p.observables.total)
      for (int k = 0; k < surface_event_count; ++k) {
        charges[k] += events.charge[k];
        counts[k] += events.count[k];
      }
    MPI_Allreduce(MPI_IN_PLACE, charges.data(), surface_event_count, MPI_DOUBLE, MPI_SUM, p.mesh.comm);
    MPI_Allreduce(MPI_IN_PLACE, counts.data(), surface_event_count, MPI_UINT64_T, MPI_SUM, p.mesh.comm);
    const auto emitted = charges[secondary_event] + charges[photo_event] + charges[thermal_event];
    check(std::abs(charges[absorbed_event] - emitted - p.surface_charge() -
                   global_sum(p.electrode_charge, p.mesh.comm)) < 1e-10 &&
              std::abs(charges[injected_event] - charges[escaped_event] -
                   global_sum(p.external_charge, p.mesh.comm)) < 1e-10 &&
              std::abs(p.plasma_charge() + charges[absorbed_event] - emitted + charges[escaped_event] -
                   charges[injected_event] - state.initial_charge) < 1e-10 &&
              counts[absorbed_event] == global_sum(p.dielectric_hits + p.electrode_hits, p.mesh.comm) &&
              counts[secondary_event] + counts[photo_event] + counts[thermal_event] == global_sum(p.emitted, p.mesh.comm) &&
              counts[reflected_event] == global_sum(p.reflected, p.mesh.comm) &&
              counts[escaped_event] == global_sum(p.escaped, p.mesh.comm) &&
              counts[injected_event] == global_sum(p.injected, p.mesh.comm),
          "tag/species ledgers agree with plasma, surface, electrode and external conservation", p.mesh.comm);
    check(std::abs(p.plasma_charge() + p.surface_charge() +
                   global_sum(p.electrode_charge - p.external_charge, p.mesh.comm) -
                   state.initial_charge) < 1e-10,
          "restart charge conservation", p.mesh.comm);
  }
}
void equivalent(const ParticleSet &a, const Field &af, const ParticleSet &b, const Field &bf,
                bool exact) {
  check(a.particles.size() == b.particles.size() && a.birth_counter == b.birth_counter,
        "particle count and persistent birth counter", a.mesh.comm);
  std::map<std::uint64_t, const Particle *> lookup;
  for (const auto &p : a.particles)
    lookup.emplace(p.id, &p);
  bool okay = true;
  double error = 0;
  for (const auto &p : b.particles) {
    const auto found = lookup.find(p.id);
    if (found == lookup.end()) {
      okay = false;
      continue;
    }
    const auto &q = *found->second;
    okay = okay && p.random_state == q.random_state && p.species == q.species &&
           p.weight == q.weight && b.charge(p) == a.charge(q) && b.mass(p) == a.mass(q);
    error = finite_max(error, norm(p.x - q.x) + norm(p.v - q.v));
  }
  for (std::size_t ci = 0; ci < a.surface.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      for (int i = 0; i < 4; ++i)
        error = finite_max(error, std::abs(a.surface[ci][face][i] - b.surface[ci][face][i]));
  for (std::size_t i = 0; i < af.potential.size(); ++i)
    error = finite_max(error, std::abs(af.potential[i] - bf.potential[i]));
  check(okay && global_max(error, a.mesh.comm) < (exact ? 1e-15 : 1e-9),
        "positions, velocities, fields, surface charge and RNG", a.mesh.comm);
  okay = a.observables.faces.size() == b.observables.faces.size() &&
         a.observables.window_start == b.observables.window_start &&
         a.observables.duration == b.observables.duration &&
         a.observables.last_time == b.observables.last_time;
  double ledger_error = 0;
  for (std::size_t i = 0; i < a.observables.faces.size() && okay; ++i) {
    const auto &face = a.observables.faces[i], &other = b.observables.faces[i];
    okay = face.key == other.key && face.lit_fraction == other.lit_fraction;
    for (int k = 0; k < 4; ++k)
      ledger_error = std::max(ledger_error, std::abs(face.integral[k] - other.integral[k]));
  }
  okay = okay && a.observables.total.size() == b.observables.total.size();
  for (std::size_t j = 0; j < a.observables.total.size() && okay; ++j) {
    const auto &x = a.observables.window[j], &y = b.observables.window[j];
    ledger_error = std::max({ledger_error, std::abs(x.absorbed - y.absorbed), std::abs(x.emitted - y.emitted)});
    for (const auto table : {&SurfaceObservables::total, &SurfaceObservables::step}) {
      const auto &events = (a.observables.*table)[j], &others = (b.observables.*table)[j];
      okay = okay && events.count == others.count;
      for (int k = 0; k < surface_event_count; ++k)
        ledger_error = std::max(ledger_error, std::abs(events.charge[k] - others.charge[k]));
    }
  }
  check(okay && global_max(ledger_error, a.mesh.comm) < (exact ? 1e-15 : 1e-9),
        "surface event ledger and averaging window survive restart", a.mesh.comm);
  check(std::abs(global_sum(a.sliding_heat - b.sliding_heat, a.mesh.comm)) < 1e-12 &&
            global_sum(a.surface_hops, a.mesh.comm) == global_sum(b.surface_hops, a.mesh.comm) &&
            global_sum(a.surface_slides, a.mesh.comm) == global_sum(b.surface_slides, a.mesh.comm),
        "trapped-particle energy and event ledger survives restart", a.mesh.comm);
}
} // namespace
void verify_state_io(MPI_Comm comm, const std::string &directory) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  auto mesh = distribute(rank == 0 ? make_slab(4, 0, 1, true) : RawMesh{}, comm);
  Field field(mesh);
  ParticleSet particles(mesh);
  particles.observables.options = {.003, .02, true};
  RunState state;
  state.dt = .004;
  Physics model;
  Species e;
  e.name = "electron";
  e.ppc = 4;
  e.temperature = {.2, .3, .4};
  e.drift = {.1, .05, -.6};
  e.macro_weight = .0005;
  e.inflow_tags = {11};
  Species ion = e;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = 4;
  model.species = {e, ion};
  model.magnetic = {.3, .2, .5};
  auto &law = model.surfaces[30];
  law.emitted_species = 0;
  law.photo_flux = .08;
  law.thermal_flux = .02;
  law.photo_temperature = .1;
  law.thermal_temperature = .2;
  law.secondary_temperature = .2;
  law.yield_max = .4;
  law.yield_peak_energy = .5;
  law.diffuse = .2;
  law.energy_loss = .2;
  // Zero-length global particle datasets and zero particles on individual ranks.
  particles.configure(model);
  particles.deposit(field);
  field.solve();
  write_state(mesh, field, particles, state, directory + "/empty.h5");
  {
    const auto saved = read_run_state(directory + "/empty.h5", comm);
    auto copy = read_mesh_state(directory + "/empty.h5", comm);
    Field f(copy);
    ParticleSet p(copy);
    p.configure(saved.physics);
    restore_state(directory + "/empty.h5", p, f);
    check(p.count() == 0, "empty particle dataset", comm);
  }
  {
    ParticleSet sparse(mesh);
    sparse.configure(model);
    int cell = -1;
    for (std::size_t i = 0; i < mesh.cells.size(); ++i)
      if (mesh.cells[i].material == 1) {
        cell = static_cast<int>(i);
        break;
      }
    int candidate = cell >= 0 ? rank : size, owner = size;
    MPI_Allreduce(&candidate, &owner, 1, MPI_INT, MPI_MIN, comm);
    if (rank == owner)
      sparse.particles.push_back(
          sparse.create_particle(cell, 0, mesh.cells[cell].center(), {}, .001));
    sparse.deposit(field);
    field.solve();
    RunState sparse_state = state;
    sparse_state.initial_charge = sparse.plasma_charge();
    sparse_state.field.material_epsilon = {2.5, 7};
    write_state(mesh, field, sparse, sparse_state, directory + "/sparse.h5");
    const auto saved = read_run_state(directory + "/sparse.h5", comm);
    check(saved.field.material_epsilon == std::vector<double>{2.5, 7},
          "permittivity by volume tag survives a checkpoint", comm);
    auto copy = read_mesh_state(directory + "/sparse.h5", comm);
    Field f(copy);
    ParticleSet p(copy);
    p.configure(saved.physics);
    restore_state(directory + "/sparse.h5", p, f);
    check(p.count() == 1, "empty local hyperslabs with nonempty global particles", comm);
    equivalent(sparse, field, p, f, true);
  }
  particles.initialize(model);
  state.physics = particles.physics;
  state.initial_charge = particles.plasma_charge();
  particles.deposit(field);
  field.solve();
  advance(particles, field, state, 0, 6);
  BalanceOptions balance;
  balance.threshold = 1;
  balance.min_improvement = 0;
  rebalance(mesh, particles, field, balance, true);
  state.step = 6;
  write_state(mesh, field, particles, state, directory + "/checkpoint.h5");
  {
    const auto restored = read_run_state(directory + "/checkpoint.h5", comm);
    check(restored.field.material_epsilon.empty(), "a state without volume tags above 2 stays without them", comm);
    auto copy = read_mesh_state(directory + "/checkpoint.h5", comm);
    Field f(copy, restored.epsilon);
    ParticleSet p(copy);
    p.configure(restored.physics);
    restore_state(directory + "/checkpoint.h5", p, f);
    equivalent(particles, field, p, f, true);
    p.deposit(f);
    f.solve();
    advance(particles, field, state, 6, 12);
    advance(p, f, restored, 6, 12);
    equivalent(particles, field, p, f, false);
    RunState end = restored;
    end.step = 12;
    write_state(copy, f, p, end, directory + "/same_ranks.h5");
  }
  state.step = 12;
  write_state(mesh, field, particles, state, directory + "/continuous.h5");
  MPI_Comm fewer;
  const int new_size = std::max(1, size / 2);
  MPI_Comm_split(comm, rank < new_size ? 0 : MPI_UNDEFINED, rank, &fewer);
  if (fewer != MPI_COMM_NULL) {
    {
      const auto restored = read_run_state(directory + "/checkpoint.h5", fewer);
      auto copy = read_mesh_state(directory + "/checkpoint.h5", fewer);
      Field f(copy, restored.epsilon);
      ParticleSet p(copy);
      p.configure(restored.physics);
      restore_state(directory + "/checkpoint.h5", p, f);
      p.deposit(f);
      f.solve();
      advance(p, f, restored, 6, 12);
      RunState end = restored;
      end.step = 12;
      write_state(copy, f, p, end, directory + "/changed_ranks.h5");
    }
    MPI_Comm_free(&fewer);
  }
  MPI_Barrier(comm);
  if (rank == 0)
    std::cout << "PASS parallel_HDF5_empty_roundtrip_restart ranks=" << size << "->" << new_size
              << '\n';
}
} // namespace ps
