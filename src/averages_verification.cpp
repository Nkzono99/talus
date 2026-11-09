#include "plasmasim/state_io.hpp"
#include "plasmasim/balance.hpp"
#include <algorithm>
#include <filesystem>
#include <iostream>

namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int good = ok, all;
  MPI_Allreduce(&good, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, "EMA verification failed: " + message);
}
bool close(double a, double b, double tol = 3e-13) {
  return std::abs(a - b) <= tol * std::max({1., std::abs(a), std::abs(b)});
}
void equivalent(const ExponentialAverages &a, const ExponentialAverages &b, MPI_Comm comm) {
  double error = 0;
  const auto compare = [&](const std::vector<double> &x, const std::vector<double> &y) {
    if (x.size() != y.size()) { error = 1e100; return; }
    for (std::size_t i = 0; i < x.size(); ++i) error = std::max(error, std::abs(x[i] - y[i]));
  };
  compare(a.potential, b.potential); compare(a.cells, b.cells);
  for (const auto &entry : a.faces) compare(entry.second, b.faces.at(entry.first));
  error = global_max(error, comm);
  int rank, size;
  MPI_Comm_rank(comm, &rank); MPI_Comm_size(comm, &size);
  if (!rank) std::cout << "EMA checkpoint accumulator max_error=" << error << " ranks=" << size << '\n';
  check(a.options.tau == b.options.tau && a.options.start == b.options.start &&
        a.options.every == b.options.every && a.weight == b.weight && a.last_time == b.last_time &&
        a.effective_start == b.effective_start && a.origin_step == b.origin_step &&
        a.pending_time == b.pending_time && a.faces.size() == b.faces.size() &&
        (size == 1 ? error == 0 : error < 1e-10),
        "bit-identical checkpoint accumulators including pending events", comm);
}
void synthetic_step(ParticleSet &p, Field &f, int step, double dt, double input) {
  p.observables.begin_step();
  for (std::size_t ci = 0; ci < p.mesh.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face) if (observable_face(p.mesh.cells[ci], face)) {
      const double area = p.mesh.cells[ci].area(face);
      for (std::size_t s = 0; s < p.physics.species.size(); ++s) {
        // Impulses on skipped steps; dividing by dt or dropping these is wrong.
        if (step % 3 == 1) {
          p.observables.record(p.mesh.cells[ci], face, s, absorbed_event, -(s + 1.) * area * dt * 3);
          p.observables.record(p.mesh.cells[ci], face, s, photo_event, -(s + 1.) * area * dt * 6);
        }
      }
    }
  p.deposit(f, p.averages.due(step, step * dt) ? &p.averages.deposition : nullptr);
  PS_PETSC(VecSet(f.phi, input));
  f.gather();
  for (auto &e : f.electric) e = {input, -2 * input, .5 * input};
  p.averages.sample(f, p, step, dt);
}
}
void verify_averages(MPI_Comm comm, const std::string &directory) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto mesh = distribute(rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{}, comm);
  Field field(mesh);
  Physics model;
  Species s;
  s.name = "test"; s.mass = 2; s.density = 3; s.ppc = 256;
  s.drift = {.4, -.3, .2}; s.temperature = {.2, .7, 1.3};
  model.species = {s};
  ParticleSet p(mesh);
  p.initialize(model);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int f = 0; f < 4; ++f) if (observable_face(mesh.cells[ci], f))
      for (int j = 0; j < 4; ++j) if (j != f)
        p.surface[ci][f][j] = .37 * mesh.cells[ci].area(f) / 3;
  const double dt = .01, tau = .17;
  p.averages.reset(mesh, 1, {tau, 0, 3});
  synthetic_step(p, field, 1, dt, 2.5);
  synthetic_step(p, field, 2, dt, 2.5);
  check(p.averages.weight == 0 && p.averages.pending_time == 2 * dt,
        "cadence and pending interval", comm);
  synthetic_step(p, field, 3, dt, 2.5);
  bool good = true;
  for (double x : p.averages.potential) good &= close(p.averages.corrected(x), 2.5);
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    for (int d = 0; d < 3; ++d)
      good &= close(p.averages.corrected(p.averages.cells[i * p.averages.cell_width() + d]), field.electric[i][d]);
  check(good && close(p.averages.weight, 1 - std::exp(-3 * dt / tau)),
        "constant first sample / electric / bias weight", comm);
  good = true;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    for (int j = 0; j < 7; ++j)
      good &= close(p.averages.corrected(p.averages.cells[i * p.averages.cell_width() + 3 + j]),
                    p.averages.deposition[i * 7 + j] / mesh.cells[i].volume);
  check(good, "density and velocity moments normalized by cell volume and bias weight", comm);
  const auto surface = surface_fields(field, p, false);
  good = true;
  for (const auto &entry : p.averages.faces) {
    const auto ci = entry.first / 4 - mesh.cell_offsets[mesh.rank];
    const int f = entry.first % 4;
    good &= close(p.averages.corrected(entry.second[0]), face_sigma(mesh, surface, ci, f));
    good &= close(p.averages.corrected(entry.second[1]), face_fields(field, surface, ci, f)[2]);
    good &= close(p.averages.corrected(entry.second[2]), -1);
    good &= close(p.averages.corrected(entry.second[3]), -2);
  }
  check(good, "unfiltered consistent flux / sigma / signed interval flux", comm);
  // Independent statistical oracle for a loaded anisotropic drifting Maxwellian.
  std::array<double, 7> moments{};
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    for (int j = 0; j < 7; ++j) moments[j] += p.averages.deposition[i * 7 + j];
  MPI_Allreduce(MPI_IN_PLACE, moments.data(), 7, MPI_DOUBLE, MPI_SUM, comm);
  const double n = p.count();
  good = close(moments[0], s.density); // unit box
  for (int d = 0; d < 3; ++d) {
    good &= std::abs(ExponentialAverages::velocity(moments.data(), d) - s.drift[d]) <
            6 * std::sqrt(s.temperature[d] / s.mass / n);
    good &= std::abs(ExponentialAverages::temperature(moments.data(), d, s.mass) - s.temperature[d]) <
            s.temperature[d] * (6 * std::sqrt(2 / n) + 1 / n);
  }
  check(good, "Maxwellian density, drift and diagonal temperature (6 sigma)", comm);
  // Unequal sample occupancies: temperature must use the EMA of number moments,
  // including between-sample drift variance, not the mean of temperatures.
  std::array<double, 7> mixed{};
  const double a = ExponentialAverages::alpha(.04, .2);
  const std::array<double, 7> first{2, 4, -2, 6, 8, 2, 18}, second{1, -1, 3, 2, 1, 9, 4};
  for (int j = 0; j < 7; ++j) {
    ExponentialAverages::accumulate(mixed[j], first[j], a);
    ExponentialAverages::accumulate(mixed[j], second[j], a);
  }
  const double fraction = 2 * (1 - a) / (2 * (1 - a) + 1);
  good = true;
  for (int d = 0; d < 3; ++d) {
    const double u1 = first[1 + d] / 2, u2 = second[1 + d];
    good &= close(ExponentialAverages::velocity(mixed.data(), d), fraction * u1 + (1 - fraction) * u2);
    good &= close(ExponentialAverages::temperature(mixed.data(), d, 7),
                   7 * fraction * (1 - fraction) * (u1 - u2) * (u1 - u2));
  }
  check(good, "density-weighted first/second EMA moments and central temperature", comm);
  p.averages.reset(mesh, 1, {tau, 0, 3});
  for (int step = 1; step <= 12; ++step) {
    synthetic_step(p, field, step, dt, step <= 3 ? 0 : 2.5);
    if (step % 3 == 0) {
      const double expected = step == 3 ? 0 : 2.5 * (1 - std::exp(-(step - 3) * dt / tau)) /
                                                           (1 - std::exp(-step * dt / tau));
      good = true;
      for (double x : p.averages.potential) good &= close(p.averages.corrected(x), expected);
      check(good, "analytic bias-corrected exponential step response", comm);
    }
  }
  // Save between updates; pending charges must survive unchanged.
  synthetic_step(p, field, 13, dt, 2.5);
  RunState run;
  run.dt = dt; run.step = 13;
  const auto path = directory + "/checkpoint.h5";
  write_state(mesh, field, p, run, path);
  auto restart_mesh = read_mesh_state(path, comm);
  const auto saved = read_run_state(path, comm);
  Field restart_field(restart_mesh);
  ParticleSet restart(restart_mesh);
  restart.configure(saved.physics);
  restore_state(path, restart, restart_field);
  equivalent(p.averages, restart.averages, comm);
  for (int step = 14; step <= 18; ++step) {
    synthetic_step(p, field, step, dt, 2.5);
    synthetic_step(restart, restart_field, step, dt, 2.5);
  }
  equivalent(p.averages, restart.averages, comm);
  run.step = 18;
  // Use the exact state that is about to move. Independent MPI continuations
  // above may differ by reduction roundoff before any redistribution occurs.
  write_state(restart_mesh, restart_field, restart, run, directory + "/fixture.h5");
  // Deliberately skew particle work, then require per-cell and face identity.
  for (auto &particle : restart.particles)
    if (restart_mesh.cells[particle.cell].order > restart_mesh.global_cells / 4) particle.weight = 0;
  restart.particles.erase(std::remove_if(restart.particles.begin(), restart.particles.end(),
      [](const Particle &p) { return p.weight == 0; }), restart.particles.end());
  BalanceOptions balance;
  balance.threshold = 1; balance.min_improvement = 0;
  const auto moved = rebalance(restart_mesh, restart, restart_field, balance, true);
  check(restart_mesh.size == 1 || moved.changed, "rebalance exercised", comm);
  write_state(restart_mesh, restart_field, restart, run, directory + "/rebalanced.h5");
  auto next = restart.averages.options;
  next.tau *= 2;
  restart.averages.override_options(restart_mesh, 1, next, 18, 18 * dt);
  check(restart.averages.weight == 0 && restart.averages.pending_time == 0 &&
            restart.averages.effective_start == 18 * dt && !restart.averages.due(19, 19 * dt) &&
            restart.averages.due(21, 21 * dt), "diagnostic override resets history and cadence", comm);
  restart.averages.reset(restart_mesh, 1, {tau, .205, 3});
  check(!restart.averages.due(18, .18) && restart.averages.due(21, .21), "start threshold", comm);
  check(close(ExponentialAverages::alpha(1e-18, 1), 1e-18, 1e-32), "small alpha expm1", comm);
  if (!rank) std::cout << "PASS EMA constant, step, flux, Maxwellian_6sigma N=" << n
                      << ", checkpoint, rebalance, overrides\nEMA VERIFICATIONS PASSED\n";
}
} // namespace ps
