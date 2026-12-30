#include "talus/balance.hpp"
#include "talus/output.hpp"
#include "talus/state_io.hpp"
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <sstream>

namespace ps {
namespace {
void check(bool pass, const char *message, MPI_Comm comm) {
  int good = pass, all;
  MPI_Allreduce(&good, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, std::string("Observable verification failed: ") + message);
}
Physics pair_model(int ppc = 8) {
  Physics model;
  Species e;
  e.name = "electron";
  e.ppc = ppc;
  Species ion = e;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = 20;
  model.species = {e, ion};
  return model;
}
void loading(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto m = distribute(rank == 0 ? make_slab(8, .06, 2.5, true) : RawMesh{}, comm);
  ParticleSet p(m);
  p.initialize(pair_model(8));
  std::vector<std::array<std::uint64_t, 2>> count(m.cells.size());
  bool good = true, paired = true;
  std::uint64_t fingerprint = 0, all_fingerprint;
  for (std::size_t i = 0; i < p.particles.size(); ++i) {
    const auto &a = p.particles[i];
    ++count[a.cell][a.species];
    good = good && a.weight == p.physics.species[a.species].macro_weight;
    if (a.species == 0)
      paired = paired && i + 1 < p.particles.size() && p.particles[i + 1].x == a.x;
    fingerprint ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0];
  }
  double expected_total = 0, variance = 0;
  std::uint64_t small = std::numeric_limits<std::uint64_t>::max(), large = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci) {
    if (m.cells[ci].material != 1) continue;
    const double expected = m.cells[ci].volume / p.physics.species[0].macro_weight;
    good = good && count[ci][0] == count[ci][1] &&
           count[ci][0] >= std::floor(expected + 1e-10) &&
           count[ci][0] <= std::ceil(expected - 1e-10);
    small = std::min(small, count[ci][0]); large = std::max(large, count[ci][0]);
    expected_total += expected;
    const double fraction = expected - std::floor(expected);
    variance += fraction * (1 - fraction);
  }
  MPI_Allreduce(MPI_IN_PLACE, &small, 1, MPI_UINT64_T, MPI_MIN, comm);
  MPI_Allreduce(MPI_IN_PLACE, &large, 1, MPI_UINT64_T, MPI_MAX, comm);
  MPI_Allreduce(&fingerprint, &all_fingerprint, 1, MPI_UINT64_T, MPI_BXOR, comm);
  const auto number = p.count();
  const double difference = number / 2. - global_sum(expected_total, comm);
  // Independent per-cell Bernoulli rounds, |X-E X|<=1. Bernstein's bound
  // with L=log(2/1e-9): sqrt(2 V L)+2 L/3 gives two-sided risk <=1e-9.
  const double log_tail = std::log(2e9);
  const double rounding_bound = std::sqrt(2 * global_sum(variance, comm) * log_tail) + 2 * log_tail / 3;
  check(good && paired && small < 2 && large > 15 &&
            std::abs(difference) < rounding_bound &&
            std::abs(p.plasma_charge()) < 1e-12,
        "equal weights, neutral pairs, floor/Bernoulli counts on a graded mesh", comm);
  auto explicit_model = pair_model();
  explicit_model.species[0].macro_weight = .0007;
  explicit_model.species[1].macro_weight = .0011;
  ParticleSet explicit_load(m);
  explicit_load.initialize(explicit_model);
  good = true;
  for (const auto &a : explicit_load.particles)
    good = good && a.weight == explicit_model.species[a.species].macro_weight;
  check(good, "explicit species weights control initial weights", comm);
  auto old_model = pair_model();
  old_model.equal_weight = false;
  ParticleSet old(m);
  old.initialize(old_model);
  good = true;
  for (const auto &a : old.particles)
    good = good && a.weight == m.cells[a.cell].volume / 8;
  check(good, "explicit legacy volume loading", comm);
  if (!rank)
    std::cout << std::setprecision(17) << "PASS equal_weight_initialization count=" << number
              << " fingerprint=" << all_fingerprint << " range=" << small << ',' << large
              << " rounding_difference=" << difference << '\n';
}
void plane(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto m = distribute(rank == 0 ? make_slab(8, 0, 1, true) : RawMesh{}, comm, {{1, 1, 0}});
  constexpr double eps = 4, h = .35, length = 1 - h, sigma = 1;
  for (double rho : {0., .8}) {
    Field f(m, eps);
    ParticleSet p(m);
    p.configure(pair_model(0));
    for (std::size_t ci = 0; ci < m.cells.size(); ++ci) {
      const auto &c = m.cells[ci];
      if (c.material == 1)
        for (int face = 0; face < 4; ++face)
          if (c.boundary[face] == 30)
            for (int i = 0; i < 4; ++i)
              if (i != face) p.surface[ci][face][i] = sigma * c.area(face) / 3;
    }
    p.deposit(f);
    for (const auto &c : m.cells)
      if (c.material == 1) {
        std::array<double, 4> q;
        q.fill(rho * c.volume / 4);
        f.add(c, q);
      }
    f.assemble_load();
    f.solve();
    const auto electric = f.electric;
    const auto values = surface_fields(f, p, true);
    const double phi = (sigma + rho * length / 2) / (eps / h + 1 / length);
    const double exact = phi / length - rho * length / 2;
    double flux_error = 0, raw_error = 0, sigma_error = 0, charge = 0, integral = 0;
    for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
      for (int face = 0; face < 4; ++face)
        if (observable_face(m.cells[ci], face)) {
          const auto field = face_fields(f, values, ci, face);
          const auto area = m.cells[ci].area(face);
          integral += area * field[2];
          charge += area * face_sigma(m, values, ci, face);
          if (m.cells[ci].boundary[face] == 30) {
            flux_error = std::max({flux_error, std::abs(field[2] - exact), std::abs(field[3] - exact)});
            raw_error += area * std::abs(field[1] - exact);
            sigma_error = std::max(sigma_error, std::abs(face_sigma(m, values, ci, face) - sigma));
          }
        }
    check(global_max(flux_error, comm) < 1e-9 && global_max(sigma_error, comm) < 1e-12 &&
              std::abs(global_sum(charge, comm) - p.surface_charge()) < 1e-12 &&
              std::abs(global_sum(integral, comm) + rho * length) < 1e-9 && f.electric == electric,
          "plane sheet flux, volume RHS subtraction, Gauss law and unchanged pusher", comm);
    if (rho > 0)
      check(global_sum(raw_error, comm) > .01, "raw plane field retains its finite-cell bias", comm);
    // Redistribute the same node load between two faces: a field-invisible mode.
    bool changed = false;
    std::map<PetscInt, std::array<int, 3>> seen;
    for (std::size_t ci = 0; ci < m.cells.size() && !changed; ++ci)
      for (int face = 0; face < 4 && !changed; ++face)
        if (observable_face(m.cells[ci], face))
          for (int i = 0; i < 4 && !changed; ++i) {
            if (i == face) continue;
            const auto gid = m.cells[ci].gid[i];
            if (seen.count(gid)) {
              auto old = seen[gid];
              p.surface[old[0]][old[1]][old[2]] += .123;
              p.surface[ci][face][i] -= .123;
              changed = true;
            } else seen[gid] = {static_cast<int>(ci), face, i};
          }
    const auto perturbed = surface_fields(f, p, false);
    double error = 0;
    for (std::size_t i = 0; i < values.sigma.size(); ++i)
      error = std::max(error, std::abs(values.sigma[i] - perturbed.sigma[i]));
    check(global_sum(changed, comm) > 0 && global_max(error, comm) < 1e-12,
          "face charge is invariant under the face-load null space", comm);
    const auto raw = global_sum(raw_error, comm), flux = global_max(flux_error, comm);
    if (!rank) std::cout << "PASS consistent_flux_plane rho=" << rho << " raw_error=" << raw
                         << " flux_error=" << flux << '\n';
  }
}
RawMesh sphere_mesh(int n) {
  // Small port of exp/surface-field/b_sphere.py::ogrid, R=1, outer box [-2,2]^3.
  auto raw = make_slab(n, 0, 1, false);
  for (auto &x : raw.points) x = 4. * x - V3{2, 2, 2};
  for (auto &c : raw.cells) {
    V3 center{};
    for (auto v : c.v) center = center + .25 * raw.points[v];
    c.material = std::max({std::abs(center[0]), std::abs(center[1]), std::abs(center[2])}) < 1 ? 2 : 1;
  }
  for (auto &x : raw.points) {
    const double s = std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])}), r = norm(x);
    if (r == 0) continue;
    if (s <= 1) x = (s / r) * x;
    else x = ((2 - s) / r + 2 * (s - 1) / s) * x;
  }
  for (auto &face : raw.faces) face.second = 10;
  return raw;
}
std::array<double, 2> sphere(int n, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto m = distribute(rank == 0 ? sphere_mesh(n) : RawMesh{}, comm);
  Field f(m, 1, [](const Node &node) { return 1 / norm(node.x); });
  ParticleSet p(m);
  p.configure(pair_model(0));
  double area = 0;
  for (const auto &c : m.cells)
    if (c.material == 1)
      for (int face = 0; face < 4; ++face) if (c.boundary[face] == 30) area += c.area(face);
  const double scale = 4 * pi / global_sum(area, comm);
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (m.cells[ci].material == 1 && m.cells[ci].boundary[face] == 30)
        for (int i = 0; i < 4; ++i)
          if (i != face) p.surface[ci][face][i] = scale * m.cells[ci].area(face) / 3;
  p.deposit(f);
  f.solve();
  const auto v = surface_fields(f, p, true);
  double raw = 0, flux = 0, area_sum = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (m.cells[ci].material == 1 && m.cells[ci].boundary[face] == 30) {
        const auto field = face_fields(f, v, ci, face);
        const double a = m.cells[ci].area(face);
        raw += a * std::pow(field[1] - 1, 2);
        flux += a * std::pow(field[2] - 1, 2);
        area_sum += a;
      }
  area_sum = global_sum(area_sum, comm);
  raw = std::sqrt(global_sum(raw, comm) / area_sum);
  flux = std::sqrt(global_sum(flux, comm) / area_sum);
  if (!rank) std::cout << "consistent_flux_sphere n=" << n << " raw_rms=" << raw << " flux_rms=" << flux << '\n';
  return {raw, flux};
}
// A floating conductor under a dielectric layer: E_n = Q / (eps A) on the faces that touch no plasma.
void buried_conductor(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make_slab(4, 0, 1, true);
    for (auto &face : raw.faces) if (face.second == 10) face.second = 12;
  }
  MeshOptions options;
  options.periodic = {1, 1, 0};
  options.floating_tags = {12};
  auto m = distribute(std::move(raw), comm, options);
  FieldOptions field_options;
  field_options.floating = {{12, 1}};
  Field f(m, 4, {}, field_options);
  ParticleSet p(m);
  auto physics = pair_model(0);
  physics.floating = field_options.floating;
  p.configure(physics);
  p.deposit(f); f.solve();
  const auto values = surface_fields(f, p, true);
  double error = 0, faces = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (m.cells[ci].boundary[face] == 12) {
        ++faces;
        const auto field = face_fields(f, values, ci, face);
        for (int i = 1; i < 4; ++i) error = finite_max(error, std::abs(field[i] - .25));
      }
  check(global_sum(faces, comm) > 0 && global_max(error, comm) < 1e-7,
        "normal field of a buried floating conductor", comm);
  if (!rank) std::cout << "PASS buried_conductor_normal_field\n";
}
void average_window(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto m = distribute(rank == 0 ? make_slab(4, 0, 1, true) : RawMesh{}, comm);
  ParticleSet p(m);
  p.observables.options = {.15, .2, true};
  p.configure(pair_model(0));
  Field f(m, 4, [](const Node &) { return 2.; });
  p.deposit(f); f.solve();
  for (int step = 1; step <= 5; ++step) {
    p.observables.begin_step();
    for (const auto &c : m.cells)
      for (int face = 0; face < 4; ++face)
        if (observable_face(c, face)) p.observables.record(c, face, 0, absorbed_event, -.1);
    p.observables.sample(f, p, step * .1, .1);
  }
  bool good = std::abs(p.observables.window_start - .35) < 1e-14 &&
              std::abs(p.observables.duration - .15) < 1e-14;
  const auto &observables = p.observables;
  for (std::size_t i = 0; i < observables.faces.size(); ++i) {
    good = good && std::abs(observables.faces[i].integral[0] - .3) < 1e-10 &&
           std::abs(observables.window[observables.row(i, 0)].absorbed + .15) < 1e-13 &&
           observables.total[observables.row(i, 0)].count[absorbed_event] == 5;
  }
  check(good, "partial timestep averaging start/reset and lifetime ledger", comm);
  p.observables.override_options(p.observables.options, .5);
  check(std::abs(p.observables.duration - .15) < 1e-14,
        "identical restart diagnostics preserve integrals", comm);
  p.observables.override_options({.1, 0, false}, .5);
  good = p.observables.window_start == .5 && p.observables.duration == 0;
  for (std::size_t i = 0; i < observables.faces.size(); ++i) {
    const auto &events = observables.total[observables.row(i, 0)];
    good = good && observables.faces[i].integral == std::array<double, 4>{} &&
           events.count[absorbed_event] == 5 && std::abs(events.charge[absorbed_event] + .5) < 1e-14;
  }
  check(good, "diagnostic_restart_override_resets_only_averages", comm);
  // Windows that begin long after the start of the run still close at their last step.
  ParticleSet late(m);
  late.observables.options = {2, .01, false};
  late.configure(pair_model(0));
  good = true;
  for (int step = 1996; step <= 3000; ++step) {
    late.observables.begin_step();
    late.observables.sample(f, late, step * .001, .001);
    const int into = step <= 2000 ? 0 : (step - 2001) % 10 + 1; // steps in the present window
    good = good && std::abs(late.observables.duration - .001 * into) < 1e-12 &&
           (into == 0 || std::abs(late.observables.window_start - .001 * (step - into)) < 1e-12);
  }
  check(good, "every averaging window holds all of its steps", comm);
  if (!rank) std::cout << "PASS surface_average_window_and_reset\n";
}
// The averages keep what they need of the mesh from one step to the next. After cells have moved between the
// ranks, they still integrate the fields of the present faces.
void average_after_repartition(MPI_Comm comm) {
  auto m = distribute([&] {
    int rank;
    MPI_Comm_rank(comm, &rank);
    return rank == 0 ? make_slab(4, 0, 1, true) : RawMesh{};
  }(), comm);
  ParticleSet p(m);
  p.observables.options = {0, 0, true};
  p.initialize(pair_model(8)); // only half of the cells hold particles
  p.averages.reset(m, 2, {.3, 0, 1});
  const double part = ExponentialAverages::alpha(.1, .3);
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (m.cells[ci].material == 1 && m.cells[ci].boundary[face] == 30)
        for (int i = 0; i < 4; ++i)
          if (i != face) p.surface[ci][face][i] = m.cells[ci].area(face) * m.cells[ci].x[i][0];
  Field f(m, 4, [](const Node &n) { return n.x[1]; });
  bool good = true;
  for (int step = 1; step <= 4; ++step) {
    if (step == 3) {
      BalanceOptions options;
      options.min_improvement = 0;
      check(rebalance(m, p, f, options, true).changed == (m.size > 1), "cells move between the ranks", comm);
    }
    p.deposit(f, &p.averages.deposition);
    f.solve();
    const auto before = p.observables.faces;
    const auto earlier = p.averages.faces;
    p.observables.sample(f, p, step * .1, .1);
    p.averages.sample(f, p, step, .1);
    const auto now = surface_fields(f, p, true);
    for (std::size_t i = 0; i < before.size(); ++i) {
      const auto &face = p.observables.faces[i];
      const auto fields = face_fields(f, now, face.cell, face.face);
      for (int k = 0; k < 4; ++k) good = good && std::abs(face.integral[k] - before[i].integral[k] - .1 * fields[k]) < 1e-12;
      const std::array<double, 2> latest{face_sigma(m, now, face.cell, face.face), fields[2]};
      for (std::size_t k = 0; k < 2; ++k) {
        const auto at = i * p.averages.face_width() + k;
        good = good && std::abs(p.averages.faces[at] - (1 - part) * earlier[at] - part * latest[k]) < 1e-12;
      }
    }
  }
  check(good, "surface averages after a repartition", comm);
}
}
void verify_observables(MPI_Comm comm, const std::string &) {
  loading(comm);
  plane(comm);
  const auto a = sphere(12, comm), b = sphere(20, comm);
  check(b[1] < .08 && b[1] < .35 * b[0] && b[1] < a[1],
        "charged-sphere surface flux accuracy and refinement", comm);
  buried_conductor(comm);
  average_window(comm);
  average_after_repartition(comm);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (!rank) std::cout << "PASS surface_observables_flux_and_loading\n";
}
} // namespace ps
