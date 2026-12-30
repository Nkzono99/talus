#include "talus/balance.hpp"
#include "talus/output.hpp"
#include "talus/state_io.hpp"
#include <algorithm>
#include <iostream>
#include <set>

namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int local = ok ? 1 : 0, all;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all != 0, "Extension verification failed: " + message);
}
Mesh test_mesh(MPI_Comm comm, bool dielectric = true) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return distribute(rank == 0 ? make_slab(4, 0, 1, dielectric) : RawMesh{}, comm);
}
void place(ParticleSet &p, const V3 &x, const V3 &v, int species, double weight) {
  PetscInt best = std::numeric_limits<PetscInt>::max(), all;
  int index = -1;
  for (std::size_t ci = 0; ci < p.mesh.cells.size(); ++ci) {
    const auto &c = p.mesh.cells[ci];
    const auto w = c.barycentric(x);
    if (c.material == 1 && *std::min_element(w.begin(), w.end()) >= -1e-12 && c.id < best) {
      best = c.id;
      index = static_cast<int>(ci);
    }
  }
  MPI_Allreduce(&best, &all, 1, MPIU_INT, MPI_MIN, p.mesh.comm);
  require(all < std::numeric_limits<PetscInt>::max(), "Particle test position outside plasma");
  if (best == all)
    p.particles.push_back(p.create_particle(index, species, x, v, weight));
}
Physics empty_physics() {
  Physics model;
  Species e;
  e.name = "electron";
  e.density = 0;
  e.ppc = 0;
  e.macro_weight = 1e-4;
  Species ion = e;
  ion.name = "ion";
  ion.charge = 1;
  model.species = {e, ion};
  return model;
}
void sampling(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  Species s;
  s.name = "anisotropic";
  s.mass = 2;
  s.temperature = {2, 8, 18};
  const V3 n{1. / 3, 2. / 3, -2. / 3}, variance{1, 4, 9};
  const double normal_var = 53. / 9, sigma = std::sqrt(normal_var);
  check(std::abs(incoming_flux(s, n) - sigma / std::sqrt(2 * pi)) < 1e-13,
        "oblique anisotropic flux", comm);
  Random rng{6789123 + static_cast<std::uint64_t>(rank)};
  V3 sum{}, square{};
  const int count = 50000;
  bool inward = true;
  for (int i = 0; i < count; ++i) {
    const auto v = incoming_velocity(s, n, rng);
    inward = inward && dot(v, n) > 0;
    for (int d = 0; d < 3; ++d) {
      sum[d] += v[d];
      square[d] += v[d] * v[d];
    }
  }
  int size;
  MPI_Comm_size(comm, &size);
  for (int d = 0; d < 3; ++d) {
    const double mean = global_sum(sum[d], comm) / (count * size),
                 second = global_sum(square[d], comm) / (count * size);
    const double expected_mean = variance[d] * n[d] / sigma * std::sqrt(pi / 2);
    const double expected_second = variance[d] + std::pow(variance[d] * n[d], 2) / normal_var;
    check(std::abs(mean - expected_mean) < .04 * std::sqrt(variance[d]) &&
              std::abs(second - expected_second) < .04 * expected_second,
          "flux conditional Gaussian moments", comm);
  }
  check(inward, "all sampled particles enter the domain", comm);
  s.mass = 1;
  s.temperature = {1, 1, 1};
  s.drift = {0, 0, -10};
  double integral = 0;
  const int intervals = 10000;
  const double h = 5. / intervals;
  for (int i = 0; i <= intervals; ++i) {
    const double v = i * h;
    integral += (i == 0 || i == intervals ? 1
                 : i % 2                  ? 4
                                          : 2) *
                v * std::exp(-.5 * (v + 10) * (v + 10)) / std::sqrt(2 * pi);
  }
  integral *= h / 3;
  check(std::abs(incoming_flux(s, {0, 0, 1}) / integral - 1) < 1e-8,
        "upstream-tail flux without cancellation", comm);
  s.drift[2] = -2;
  double total = 0;
  for (int i = 0; i < count; ++i)
    total += incoming_velocity(s, {0, 0, 1}, rng)[2];
  const double pdf = std::exp(-2.) / std::sqrt(2 * pi), cdf = .5 * std::erfc(std::sqrt(2.));
  const double expected = (5 * cdf - 2 * pdf) / (pdf - 2 * cdf);
  check(std::abs(global_sum(total, comm) / (count * size) - expected) < .02,
        "negative-drift flux velocity mean", comm);
  s.temperature = {};
  s.drift = {1, 2, 3};
  check(incoming_velocity(s, {0, 0, 1}, rng) == s.drift && incoming_flux(s, {0, 0, 1}) == 3,
        "cold drifting reservoir", comm);
  if (rank == 0)
    std::cout << "PASS flux_sampling (oblique anisotropy, upstream tail, cold beam)\n";
}
void species_initialization(MPI_Comm comm) {
  auto mesh = test_mesh(comm);
  ParticleSet p(mesh);
  auto model = empty_physics();
  model.species[0].density = 1;
  model.species[0].ppc = 50;
  model.species[0].temperature = {1, 2, 3};
  model.species[0].drift = {.2, -.3, .1};
  model.species[1].density = .8;
  model.species[1].ppc = 50;
  Species extra = model.species[1];
  extra.name = "doubly_charged";
  extra.charge = 2;
  extra.density = .1;
  model.species.push_back(extra);
  // Automatic equal weights maintain the matched counts for this neutral mixture.
  for (auto &s : model.species) s.macro_weight = 0;
  p.initialize(model);
  check(std::abs(p.plasma_charge()) < 1e-12, "three-species neutral quiet start", comm);
  std::set<std::uint64_t> ids;
  bool unique = true;
  V3 sum{}, square{};
  double count = 0;
  for (const auto &a : p.particles) {
    unique = unique && ids.insert(a.id).second &&
             (a.id >> 32) == static_cast<std::uint64_t>(mesh.cells[a.cell].id);
    if (a.species != 0)
      continue;
    ++count;
    for (int d = 0; d < 3; ++d) {
      sum[d] += a.v[d];
      square[d] += a.v[d] * a.v[d];
    }
  }
  check(unique, "globally disjoint cell-based particle IDs", comm);
  count = global_sum(count, comm);
  for (int d = 0; d < 3; ++d) {
    const double mean = global_sum(sum[d], comm) / count,
                 var = global_sum(square[d], comm) / count - mean * mean;
    check(std::abs(mean - model.species[0].drift[d]) < .06 &&
              std::abs(var - model.species[0].temperature[d]) <
                  .1 * model.species[0].temperature[d],
          "drifting anisotropic initial Maxwell moments", comm);
  }
  if (mesh.rank == 0)
    std::cout << "PASS multiple_species_and_initial_distribution\n";
}
double orbit(MPI_Comm comm, double dt, bool electric) {
  auto mesh = test_mesh(comm, false);
  Field f(mesh);
  ParticleSet p(mesh);
  auto model = empty_physics();
  model.magnetic = {0, 0, 4};
  p.configure(model);
  if (electric)
    for (auto &e : f.electric)
      e = {.08, 0, 0};
  place(p, {.5, .5, .5}, electric ? V3{} : V3{.08, 0, 0}, 1, 1);
  const int steps = static_cast<int>(std::round(1 / dt));
  for (int step = 1; step <= steps; ++step) {
    p.advance(f, dt, step);
    p.finish_step(f);
  }
  const V3 expected = electric
                          ? V3{.5 + .005 * (1 - std::cos(4.)), .5 + .005 * (std::sin(4.) - 4), .5}
                          : V3{.5 + .02 * std::sin(4.), .5 + .02 * (std::cos(4.) - 1), .5};
  double error = 0, speed_error = 0;
  for (const auto &a : p.particles) {
    error = finite_max(error, norm(a.x - expected));
    speed_error = finite_max(speed_error, std::abs(norm(a.v) - .08));
  }
  check(p.count() == 1 && (electric || global_max(speed_error, comm) < 1e-13),
        "magnetic speed invariant", comm);
  return global_max(error, comm);
}
void magnetized(MPI_Comm comm) {
  const auto coarse = orbit(comm, .02, false), fine = orbit(comm, .01, false);
  const auto coarse_crossed = orbit(comm, .02, true), fine_crossed = orbit(comm, .01, true);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0)
    std::cout << "magnetic_errors gyro=" << coarse << ',' << fine << " crossed=" << coarse_crossed
              << ',' << fine_crossed << std::endl;
  check(coarse / fine > 3.8 && coarse_crossed / fine_crossed > 3.8 && fine < 2e-5 &&
            fine_crossed < 2e-5,
        "gyro and crossed E/B second-order trajectory", comm);
  if (rank == 0)
    std::cout << "PASS magnetic_orbits gyro_errors=" << coarse << ',' << fine
              << " crossed_errors=" << coarse_crossed << ',' << fine_crossed << '\n';
}
void surface_models(MPI_Comm comm) {
  auto mesh = test_mesh(comm);
  Field f(mesh);
  {
    ParticleSet p(mesh);
    auto model = empty_physics();
    auto &law = model.surfaces[30];
    law.emitted_species = 0;
    law.photo_flux = 1;
    law.thermal_flux = .3;
    law.photo_temperature = law.thermal_temperature = .01;
    p.configure(model);
    p.advance(f, .02, 1);
    p.finish_step(f);
    const auto emitted = global_sum(static_cast<double>(p.emitted), comm);
    check(emitted > 230 && emitted < 290 && p.count() == static_cast<std::uint64_t>(emitted),
          "photo plus thermal emission flux", comm);
    check(p.surface_charge() > 0 && std::abs(p.plasma_charge() + p.surface_charge()) < 1e-12,
          "emitted electrons debit the local surface charge", comm);
  }
  {
    ParticleSet p(mesh);
    auto model = empty_physics();
    model.species[0].macro_weight = .1;
    auto &law = model.surfaces[30];
    law.emitted_species = 0;
    law.yield_max = 2;
    law.yield_peak_energy = .5;
    law.secondary_temperature = .01;
    p.configure(model);
    place(p, {.123, .234, .4}, {0, 0, -1}, 1, 1);
    p.advance(f, .1, 1);
    p.finish_step(f);
    check(global_sum(static_cast<double>(p.emitted), comm) == 20 && p.count() == 20,
          "secondary electron yield at peak energy", comm);
    check(std::abs(p.surface_charge() - 3) < 1e-12 && std::abs(p.plasma_charge() + 2) < 1e-12,
          "secondary production and primary absorption charge ledger", comm);
  }
  {
    ParticleSet p(mesh);
    auto model = empty_physics();
    auto &law = model.surfaces[20];
    law.specular = .25;
    law.diffuse = .5;
    law.backscatter = .1;
    law.energy_loss = .2;
    p.configure(model);
    place(p, {.1, .5, .8}, {-1, .2, .3}, 0, 1e-4);
    if (!p.particles.empty()) {
      const auto original = p.particles[0];
      p.particles.clear();
      for (int i = 0; i < 10000; ++i)
        p.particles.push_back(p.create_particle(original.cell, 0, original.x, original.v, 1e-4));
    }
    p.advance(f, .2, 1);
    p.finish_step(f);
    const auto count = p.count();
    check(count > 8300 && count < 8700 &&
              global_sum(static_cast<double>(p.reflected), comm) == count,
          "probabilistic surface reflection frequency", comm);
    double error = 0;
    for (const auto &a : p.particles)
      error = finite_max(error, std::abs(dot(a.v, a.v) - .8 * 1.13));
    check(global_max(error, comm) < 1e-12 &&
              std::abs(p.plasma_charge() + p.surface_charge() + 1) < 1e-11,
          "reflection energy loss and wall charge", comm);
    check(std::abs(global_sum(p.reflection_heat, comm) - .2 * .565 * count * 1e-4) < 1e-12,
          "reflection heat ledger", comm);
  }
  if (mesh.rank == 0)
    std::cout << "PASS photo_thermal_secondary_reflection\n";
}
void driven_pic(MPI_Comm comm, const std::string &directory) {
  auto mesh = test_mesh(comm);
  Field f(mesh);
  ParticleSet p(mesh);
  auto model = empty_physics();
  model.magnetic = {.2, .3, .5};
  for (auto &s : model.species) {
    s.density = 1;
    s.ppc = 4;
    s.temperature = {.2, .3, .4};
    s.drift = {0, 0, -.3};
    s.inflow_tags = {11};
    s.macro_weight = 2e-4;
  }
  auto &law = model.surfaces[30];
  law.emitted_species = 0;
  law.photo_flux = .3;
  law.photo_temperature = .1;
  p.initialize(model);
  const double initial = p.plasma_charge();
  p.deposit(f);
  f.solve();
  for (int step = 1; step <= 25; ++step) {
    p.advance(f, .004, step);
    p.deposit(f);
    f.solve();
    p.finish_step(f);
    if (step == 10) {
      BalanceOptions options;
      options.threshold = 1;
      options.min_improvement = 0;
      rebalance(mesh, p, f, options);
    }
    check(std::abs(p.plasma_charge() + p.surface_charge() +
                   global_sum(p.electrode_charge - p.external_charge, comm) - initial) < 1e-11,
          "driven magnetized PIC global charge ledger", comm);
    check(std::abs(f.load_sum() - p.plasma_charge() - p.surface_charge()) < 1e-11,
          "driven PIC particle/surface deposition", comm);
  }
  const auto injected = global_sum(static_cast<double>(p.injected), comm),
             emitted = global_sum(static_cast<double>(p.emitted), comm);
  const double expected =
      2 * incoming_flux(model.species[0], {0, 0, -1}) * .1 / model.species[0].macro_weight;
  check(std::abs(injected - expected) < .12 * expected && emitted > 100 && emitted < 200,
        "sustained reservoir and photoelectron flux", comm);
  write_output(mesh, f, p, directory + "/driven", 25);
  if (mesh.rank == 0)
    std::cout << "PASS driven_magnetized_pic injected=" << injected << " expected=" << expected
              << " emitted=" << emitted << '\n';
}
// Depositing while the particles still travel between the ranks gives the same bits as afterwards, with
// particles that enter, leave, reflect and release others, and with weights that change after the drift.
void joint_step(MPI_Comm comm) {
  auto mesh = test_mesh(comm);
  Field f(mesh), g(mesh);
  auto model = empty_physics();
  model.magnetic = {.2, .3, .5};
  for (auto &s : model.species) {
    s.density = 1;
    s.ppc = 6;
    s.temperature = {1, 1.2, 1.4};
    s.inflow_tags = {11};
    s.macro_weight = 4e-4;
  }
  auto &law = model.surfaces[30];
  law.emitted_species = 0;
  law.photo_flux = 1;
  law.photo_temperature = law.secondary_temperature = .5;
  law.diffuse = .3;
  law.yield_max = 1;
  model.weights.mode = "split_merge";
  model.weights.every = 3;
  model.weights.target_ppc = 20;
  ParticleSet joint(mesh), apart(mesh);
  joint.initialize(model);
  apart.initialize(model);
  joint.deposit(f);
  f.solve();
  const double dt = .05;
  for (int step = 1; step <= 7; ++step) {
    g.electric = f.electric;
    std::vector<double> moments, expected;
    apart.advance(g, dt, step);
    apart.deposit(g, &expected);
    joint.advance_and_deposit(f, dt, step, &moments);
    bool same = f.plasma_load == g.plasma_load && moments == expected && joint.surface == apart.surface &&
                joint.particles.size() == apart.particles.size();
    for (std::size_t i = 0; same && i < joint.particles.size(); ++i) {
      const auto &p = joint.particles[i], &q = apart.particles[i];
      same = p.id == q.id && p.x == q.x && p.v == q.v && p.cell == q.cell && p.weight == q.weight &&
             p.random_state == q.random_state && p.end_kick == q.end_kick;
    }
    for (Field *field : {&f, &g}) field->assemble_load();
    PetscBool equal;
    PS_PETSC(VecEqual(f.load, g.load, &equal));
    check(same && equal, "a deposition during the drift differs from one after it", comm);
    f.solve();
    g.electric = f.electric;
    joint.finish_step(f);
    apart.finish_step(g);
  }
  std::array<std::uint64_t, 6> events{joint.injected, joint.emitted, joint.escaped, joint.reflected, joint.weight_splits,
                                      joint.weight_merges};
  MPI_Allreduce(MPI_IN_PLACE, events.data(), 6, MPI_UINT64_T, MPI_SUM, comm);
  if (mesh.rank == 0) {
    std::cout << "joint_step injected, emitted, escaped, reflected, split, merged:";
    for (const auto count : events) std::cout << ' ' << count;
    std::cout << '\n';
  }
  check(*std::min_element(events.begin(), events.end()) > 20, "too few events for the test of a joint step", comm);
  if (mesh.rank == 0) std::cout << "PASS joint_step\n";
}
} // namespace
void verify_extensions(MPI_Comm comm, const std::string &directory) {
  verify_physics(comm);
  verify_reservoirs(comm, directory + "/reservoir");
  verify_weights(comm, directory + "/weights");
  verify_shadowing(comm);
  verify_observables(comm, directory);
  verify_defects(comm);
  sampling(comm);
  species_initialization(comm);
  magnetized(comm);
  surface_models(comm);
  driven_pic(comm, directory);
  joint_step(comm);
  verify_boundaries(comm);
  verify_state_io(comm, directory + "/state");
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0)
    std::cout << "PHYSICS EXTENSION VERIFICATIONS PASSED\n";
}
} // namespace ps
