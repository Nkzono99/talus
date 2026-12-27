#include "talus/particles.hpp"
#include <algorithm>
#include <iostream>

namespace ps {
namespace {
void check(bool okay, const char *message, MPI_Comm comm) {
  int all = okay;
  MPI_Allreduce(MPI_IN_PLACE, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, std::string("Defect verification failed: ") + message);
}
Physics model(const SurfaceLaw &law = {}) {
  Physics result;
  Species s;
  s.name = "electron";
  s.ppc = 0;
  s.density = 0;
  s.macro_weight = 1;
  result.species = {s};
  result.surfaces[20] = law;
  return result;
}
int owner(const Mesh &mesh, const V3 &x) {
  PetscInt best = std::numeric_limits<PetscInt>::max(), global;
  int local = -1;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    const auto w = c.barycentric(x);
    if (*std::min_element(w.begin(), w.end()) >= -c.barycentric_tolerance(x, 1e-12) && c.id < best) {
      best = c.id;
      local = ci;
    }
  }
  MPI_Allreduce(&best, &global, 1, MPIU_INT, MPI_MIN, mesh.comm);
  require(global != std::numeric_limits<PetscInt>::max(), "Test point outside mesh");
  return global == best ? local : -1;
}
// Port of exp/defects/verify/pc04_trapped_physical.py. Independent scalar
// normal/tangent hop reference, with the production stream's azimuth draw skipped.
std::pair<int, int> reference(const SurfaceLaw &law, Random rng, double u, double vt, double r) {
  int reflections = 0;
  for (int hit = 0; hit < 1000; ++hit) {
    const double draw = rng.uniform();
    if (draw >= law.specular + law.diffuse + law.backscatter)
      return {0, reflections};
    ++reflections;
    const double loss = std::sqrt(1 - law.energy_loss);
    if (draw >= law.specular && draw < law.specular + law.diffuse) {
      const double speed = loss * std::hypot(u, vt), cosine = std::sqrt(rng.uniform());
      rng.uniform();
      u = speed * cosine;
      vt = speed * std::sqrt(1 - cosine * cosine);
    } else {
      u *= loss;
      vt *= loss;
    }
    const double tau = 2 * u; // A = 1
    if (tau >= r - 1e-14)
      return {1, reflections};
    r -= tau;
  }
  return {1, reflections};
}
void reflection_tests(const Mesh &mesh) {
  Field field(mesh);
  for (auto &e : field.electric)
    e = {1, 0, 0};
  for (int mixed = 0; mixed < 2; ++mixed) {
    SurfaceLaw law;
    law.specular = mixed ? .25 : .5;
    law.diffuse = mixed ? .5 : 0;
    law.backscatter = mixed ? .1 : 0;
    law.energy_loss = mixed ? .2 : 0;
    ParticleSet p(mesh);
    p.configure(model(law));
    constexpr double dt = .1, r = .08, u = .021, vt = .3;
    const double mid = -u + (.5 * dt - r);
    const V3 x{-mid * (dt - r), .321, .654}, v{mid + .5 * dt, vt, 0};
    const int ci = owner(mesh, x);
    double expected_alive = 0, expected_reflections = 0;
    if (ci >= 0)
      for (int j = 0; j < 12000; ++j) {
        auto a = p.create_particle(ci, 0, x, v, 1e-4);
        const auto expected = reference(law, Random::restore_particle(a.id, a.random_state), u, vt, r);
        expected_alive += expected.first;
        expected_reflections += expected.second;
        p.particles.push_back(a);
      }
    expected_alive = global_sum(expected_alive, mesh.comm);
    expected_reflections = global_sum(expected_reflections, mesh.comm);
    p.advance(field, dt, 1);
    p.finish_step(field);
    const auto reflections = global_sum(p.reflected, mesh.comm);
    check(p.count() == static_cast<std::uint64_t>(expected_alive) && reflections == expected_reflections,
          "parabolic-hop survival and repeated surface-law draws", mesh.comm);
    check(global_sum(p.surface_hops, mesh.comm) > 0 && global_sum(p.surface_slides, mesh.comm) == 0,
          "finite parabolic hops avoid the sliding fallback", mesh.comm);
    if (mesh.rank == 0)
      std::cout << "PASS trapped_reference mixed=" << mixed << " survival=" << expected_alive / 12000
                << " reflections_per_incident=" << reflections / 12000 << '\n';
  }
  // Fully inelastic reflection invokes sliding. A_y=2, first impact t=.02,
  // remaining=.08: y moves .1*.02 + (2*.08/2)*.08 = .0084.
  SurfaceLaw law;
  law.specular = 1;
  law.energy_loss = 1;
  ParticleSet p(mesh);
  p.configure(model(law));
  for (auto &e : field.electric)
    e = {1, -2, 0};
  const V3 x{.001, .321, .654};
  const int ci = owner(mesh, x);
  if (ci >= 0)
    p.particles.push_back(p.create_particle(ci, 0, x, {}, 1));
  p.advance(field, .1, 1);
  p.finish_step(field);
  double error = 0;
  for (const auto &a : p.particles)
    error = finite_max(error, norm(a.x - V3{0, .3294, .654}));
  check(p.count() == 1 && global_max(error, mesh.comm) < 1e-12 &&
            global_sum(p.surface_slides, mesh.comm) == 1 &&
            std::abs(global_sum(p.sliding_heat, mesh.comm) - .0008) < 1e-12,
        "sliding tangent displacement and removed kinetic energy", mesh.comm);
  if (mesh.rank == 0)
    std::cout << "PASS trapped_sliding_tangent_and_energy\n";
  for (auto &e : field.electric) e = {1, 0, 0};
  for (double speed : {1e-5, 2e-8}) {
    SurfaceLaw specular;
    specular.specular = 1;
    ParticleSet capped(mesh);
    capped.configure(model(specular));
    const double mid = -speed - .03;
    const V3 start{-mid * .02, .321, .654};
    const int cell = owner(mesh, start);
    if (cell >= 0)
      capped.particles.push_back(capped.create_particle(cell, 0, start, {mid + .05, .3, 0}, 1));
    capped.advance(field, .1, 1);
    capped.finish_step(field);
    check(capped.count() == 1 && global_sum(capped.surface_slides, mesh.comm) == 1 &&
              global_sum(capped.surface_hops, mesh.comm) == (speed == 1e-5 ? 1000 : 0) &&
              global_sum(capped.sliding_heat, mesh.comm) > 0,
          "hop count and minimum-duration limits fall back to sliding", mesh.comm);
  }
  {
    constexpr double u = .021, vt = .3;
    SurfaceLaw law;
    law.specular = 1;
    law.emitted_species = 1;
    law.yield_max = 1;
    law.yield_peak_energy = .5 * (u * u + vt * vt);
    law.secondary_temperature = .1;
    auto physics = model(law);
    auto secondary = physics.species.front();
    secondary.name = "heavy_secondary";
    secondary.mass = 1e12; // emitted particles cannot return in this step
    physics.species.push_back(secondary);
    ParticleSet secondary_test(mesh);
    secondary_test.configure(physics);
    const double mid = -u - .03;
    const V3 start{-mid * .02, .321, .654};
    const int cell = owner(mesh, start);
    if (cell >= 0)
      secondary_test.particles.push_back(
          secondary_test.create_particle(cell, 0, start, {mid + .05, vt, 0}, 1));
    secondary_test.advance(field, .1, 1);
    secondary_test.finish_step(field);
    check(secondary_test.count() == 3 && global_sum(secondary_test.reflected, mesh.comm) == 2 &&
              global_sum(secondary_test.emitted, mesh.comm) == 2 &&
              std::abs(secondary_test.plasma_charge() + secondary_test.surface_charge() + 1) < 1e-12,
          "each resolved re-hit applies secondary emission and charge transfer anew", mesh.comm);
  }
  if (mesh.rank == 0)
    std::cout << "PASS trapped_caps_and_repeated_secondary_emission\n";
}
void reflection_scan(const Mesh &mesh) {
  Field field(mesh);
  std::uint64_t total_hops = 0, total_slides = 0;
  for (int channel = 0; channel < 7; ++channel)
    for (double dt : {.05, .2})
      for (int fields = 0; fields < 3; ++fields) {
        SurfaceLaw law;
        if (channel == 0 || channel == 3 || channel == 4) law.specular = 1;
        if (channel == 1 || channel == 5) law.diffuse = 1;
        if (channel == 2) law.backscatter = 1;
        if (channel == 3) law.energy_loss = .5;
        if (channel == 4 || channel == 5) law.energy_loss = 1;
        if (channel == 6) {
          law.specular = .25; law.diffuse = .5; law.backscatter = .1; law.energy_loss = .2;
        }
        auto physics = model(law);
        if (fields > 0) physics.magnetic = {0, 0, 5};
        for (auto &e : field.electric) e = {fields == 1 ? 0. : 1., 0, 0};
        ParticleSet p(mesh);
        p.configure(physics);
        // Every rank samples its own near-wall cells; ordinary cell migration is exercised.
        for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
          const auto &c = mesh.cells[cell];
          for (int face = 0; face < 4; ++face)
            if (c.boundary[face] == 20 && c.outward(face)[0] < -.9) {
              Random rng{10000 + static_cast<std::uint64_t>(c.id)};
              for (int j = 0; j < 100; ++j) {
                V3 x{};
                for (int k = 0; k < 4; ++k)
                  x = x + (k == face ? .001 : .999 / 3) * c.x[k];
                const V3 v{rng.normal(), rng.normal(), rng.normal()};
                p.particles.push_back(p.create_particle(cell, 0, x, v, 1e-4));
              }
            }
        }
        p.advance(field, dt, 1);
        p.finish_step(field);
        p.deposit(field);
        total_hops += p.surface_hops;
        total_slides += p.surface_slides;
        check(is_finite(p.kinetic_energy()), "thermal law/E/B scan remains finite", mesh.comm);
      }
  check(global_sum(total_hops, mesh.comm) > 0 && global_sum(total_slides, mesh.comm) > 0,
        "thermal scan exercises both hops and slides", mesh.comm);
  if (mesh.rank == 0)
    std::cout << "PASS trapped_thermal_scan (7 laws x 2 dt x E/B/EB)\n";
}
// A particle that starts at the wall with the speed u away from it returns after 2 u within the step,
// and again after each reflection. Its first contact is the return, not the start.
void early_return_tests(const Mesh &mesh) {
  Field field(mesh);
  for (auto &e : field.electric) e = {1, 0, 0};
  constexpr double dt = .1, vt = .3, height = 1e-6;
  double worst = 0;
  for (int backscatter = 0; backscatter < 2; ++backscatter)
    for (const auto &[u, returns] : std::vector<std::pair<double, int>>{{.03, 1}, {.021, 2}, {.011, 4}, {.004, 12}}) {
      SurfaceLaw law;
      (backscatter ? law.backscatter : law.specular) = 1;
      ParticleSet p(mesh);
      p.configure(model(law));
      const V3 x{height, .321, .654}, v{u, vt, 0};
      const int ci = owner(mesh, x);
      if (ci >= 0) p.particles.push_back(p.create_particle(ci, 0, x, v, 1));
      p.advance(field, dt, 1);
      p.finish_step(field);
      double error = 0;
      for (const auto &a : p.particles)
        error = finite_max(error, std::abs(.5 * a.v[0] * a.v[0] + a.x[0] - .5 * u * u - height));
      error = global_max(error, mesh.comm);
      worst = std::max(worst, error);
      check(p.count() == 1 && global_sum(p.reflected, mesh.comm) == static_cast<std::uint64_t>(returns) &&
                global_sum(p.surface_slides, mesh.comm) == 0,
            "a particle pulled back to its wall is reflected once per return", mesh.comm);
      // The start lies height above the wall, and the hops along the wall itself: a few heights.
      check(error < 4 * height, "a particle pulled back to its wall keeps its normal energy", mesh.comm);
    }
  // A surface that only emits. The cold secondaries fall back at once, so the charge of the particle
  // remains where it returned, 2 u vt further on.
  SurfaceLaw law;
  law.specular = 0;
  law.yield_max = 50;
  law.yield_peak_energy = .05;
  law.secondary_temperature = 1e-10;
  law.emitted_species = 0;
  ParticleSet p(mesh);
  p.configure(model(law));
  const V3 x{height, .321, .654}, v{.03, vt, 0};
  const int ci = owner(mesh, x);
  if (ci >= 0) p.particles.push_back(p.create_particle(ci, 0, x, v, 1));
  p.advance(field, dt, 1);
  p.finish_step(field);
  double charge = 0, moment = 0;
  for (std::size_t c = 0; c < mesh.cells.size(); ++c)
    for (const auto &face : p.surface[c])
      for (int j = 0; j < 4; ++j) {
        charge += face[j];
        moment += face[j] * mesh.cells[c].x[j][1];
      }
  charge = global_sum(charge, mesh.comm);
  moment = global_sum(moment, mesh.comm);
  check(global_sum(p.emitted, mesh.comm) > 10 && std::abs(charge + 1) < 1e-10 &&
            std::abs(moment / charge - (x[1] + 2 * v[0] * vt)) < 1e-4,
        "secondaries are born where the particle returns", mesh.comm);
  if (mesh.rank == 0) std::cout << "PASS trapped_early_return max_error=" << worst << '\n';
}
// The field presses thermal particles into a corner of a closed box, where up to three walls meet.
void corner_test(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make_slab(4, 0, 1, false);
    for (auto &face : raw.faces) face.second = 20;
  }
  auto mesh = distribute(std::move(raw), comm);
  FieldOptions options;
  options.neutralizing_background = true;
  Field field(mesh, 1, {}, options);
  constexpr double dt = .1;
  for (int channel = 0; channel < 4; ++channel) {
    for (auto &e : field.electric) e = {1, 1, 1};
    SurfaceLaw law;
    law.specular = channel == 0 ? 1 : channel == 3 ? .4 : 0;
    law.diffuse = channel == 1 ? 1 : channel == 3 ? .3 : 0;
    law.backscatter = channel == 2 ? 1 : channel == 3 ? .3 : 0;
    auto physics = model(law);
    physics.species[0].ppc = 10;
    physics.species[0].density = 1;
    physics.species[0].temperature = {.02, .02, .02};
    ParticleSet p(mesh);
    p.initialize(physics);
    const auto energy = [&] {
      double sum = 0;
      for (const auto &a : p.particles) sum += .5 * dot(a.v, a.v) + a.x[0] + a.x[1] + a.x[2];
      return global_sum(sum, comm) / p.count();
    };
    const auto count = p.count();
    const double before = energy();
    for (int step = 1; step <= 40; ++step) {
      p.advance(field, dt, step);
      p.finish_step(field);
    }
    // The hops use the field at their start and the push is of second order: about 2 dt^2 in 40 steps.
    check(p.count() == count && std::abs(energy() - before) < 3 * dt * dt,
          "particles pressed into a corner stay and keep their energy", comm);
  }
  // On the edge itself no time passes between the walls, and backscatter alone would go to and fro
  // between them for ever.
  for (auto &e : field.electric) e = {};
  SurfaceLaw law;
  law.specular = 0;
  law.backscatter = 1;
  ParticleSet p(mesh);
  p.configure(model(law));
  const V3 x{0, 0, .37}, v{-.3, .3, 0};
  const int ci = owner(mesh, x);
  if (ci >= 0) p.particles.push_back(p.create_particle(ci, 0, x, v, 1));
  p.advance(field, dt, 1);
  p.finish_step(field);
  int inside = 0;
  for (const auto &a : p.particles)
    inside += a.x[0] > 0 && a.x[1] > 0 && a.v[0] > 0 && a.v[1] > 0 && std::abs(norm(a.v) - norm(v)) < 1e-14;
  check(global_sum(inside, comm) == 1, "a particle on an edge leaves both walls", comm);
  if (rank == 0) std::cout << "PASS trapped_corner\n";
}
double bounce_energy(const Mesh &mesh, double dt) {
  Field field(mesh);
  for (auto &e : field.electric) e = {1, 0, 0};
  SurfaceLaw law;
  law.specular = 1;
  ParticleSet p(mesh);
  p.configure(model(law));
  const V3 x{.0001, .321, .654}, v{.006, 0, 0};
  const int ci = owner(mesh, x);
  if (ci >= 0) p.particles.push_back(p.create_particle(ci, 0, x, v, 1));
  const double initial = .5 * dot(v, v) + x[0];
  double error = 0;
  for (int step = 1; step <= std::lround(.2 / dt); ++step) {
    p.advance(field, dt, step);
    p.finish_step(field);
    for (const auto &a : p.particles)
      error = finite_max(error, std::abs(.5 * dot(a.v, a.v) + a.x[0] - initial));
  }
  check(p.count() == 1, "specular bounce survival", mesh.comm);
  return global_max(error, mesh.comm);
}
void translated_walk(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  constexpr double offset = 10000, thickness = 1e-4;
  if (rank == 0) {
    raw = make_slab(4, 0, 1, false);
    for (auto &x : raw.points) {
      x[2] *= thickness;
      x = x + V3{offset, offset, offset};
    }
    for (auto &f : raw.faces) f.second = 20;
  }
  auto mesh = distribute(std::move(raw), comm);
  Field field(mesh);
  ParticleSet p(mesh);
  p.initialize(2, 1, 100, .1, 42);
  for (std::size_t i = 0; i < p.particles.size(); ++i) p.particles.v[2][i] *= thickness;
  const auto count = p.count();
  for (int step = 0; step < 20; ++step) {
    p.drift(.05);
    p.deposit(field);
  }
  check(p.count() == count && is_finite(field.load_sum()), "translated thin-cell drift/deposit", comm);
  if (rank == 0)
    std::cout << "PASS translated_walk coordinate_over_altitude=" << offset / mesh.hmin << '\n';
}
void unresolved_walk(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make_slab(2, 0, 1, false);
    for (auto &x : raw.points) x = x + V3{1e13, 1e13, 1e13};
  }
  auto mesh = distribute(std::move(raw), comm);
  ParticleSet p(mesh);
  Physics model;
  Species s; s.name = "probe"; s.ppc = 0; s.macro_weight = 1;
  model.species = {s}; p.configure(model);
  // Every rank has an interior, stationary particle. The inexpensive walk
  // path must still reject unresolvable coordinates, even without a crossing.
  p.particles.push_back(p.create_particle(0, 0, mesh.cells[0].center(), {}, 1));
  bool rejected = false;
  try {
    p.drift(.01);
  } catch (const std::runtime_error &error) {
    rejected = std::string(error.what()).find("Cell coordinates cannot resolve") != std::string::npos;
  }
  check(rejected, "unresolvable interior walk rejected", comm);
  if (rank == 0) std::cout << "PASS unresolvable_interior_walk\n";
}
void free_space_hole(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make_slab(4, 0, 1, false);
    std::vector<RawCell> cells;
    std::map<std::array<PetscInt, 3>, int> incidence;
    for (const auto &c : raw.cells) {
      V3 center{};
      for (auto v : c.v) center = center + .25 * raw.points[v];
      if (center[0] > .25 && center[0] < .75 && center[1] > .25 && center[1] < .75 &&
          center[2] > .25 && center[2] < .75)
        continue;
      cells.push_back(c);
      for (int face = 0; face < 4; ++face) {
        std::array<PetscInt, 3> key{};
        int j = 0;
        for (int i = 0; i < 4; ++i) if (i != face) key[j++] = c.v[i];
        std::sort(key.begin(), key.end());
        ++incidence[key];
      }
    }
    raw.cells.swap(cells);
    raw.faces.clear();
    for (const auto &entry : incidence)
      if (entry.second == 1) raw.faces[entry.first] = 10;
    std::map<PetscInt, PetscInt> used;
    for (const auto &c : raw.cells) for (auto v : c.v) used.emplace(v, 0);
    std::vector<V3> points;
    for (auto &entry : used) {
      entry.second = points.size();
      points.push_back(raw.points[entry.first]);
    }
    for (auto &c : raw.cells) for (auto &v : c.v) v = used.at(v);
    std::map<std::array<PetscInt, 3>, int> faces;
    for (const auto &entry : raw.faces) {
      auto key = entry.first;
      for (auto &v : key) v = used.at(v);
      faces[key] = entry.second;
    }
    raw.faces.swap(faces);
    raw.points.swap(points);
    mark_free_space_boundary(raw);
  }
  auto mesh = distribute(std::move(raw), comm);
  // The mesh_state route must make exactly the same classification.
  std::vector<std::array<int, 4>> before;
  for (const auto &c : mesh.cells) before.push_back(c.boundary);
  mark_free_space_boundary(mesh);
  bool same = true;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i) same = same && before[i] == mesh.cells[i].boundary;
  check(same, "free-space raw and reused mesh boundary classifications agree", comm);
  FieldOptions opts;
  opts.free_space = true;
  Field field(mesh, 1, [](const Node &) { return .7; }, opts);
  field.solve();
  double error = 0, holes = 0;
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    if (mesh.nodes[i].boundary == 10) {
      ++holes;
      error = finite_max(error, std::abs(field.potential[i] - .7));
    }
  check(global_sum(holes, comm) > 0 && global_max(error, comm) < 1e-9 &&
            is_finite(field.relative_residual) && field.relative_residual < 1e-8,
        "free-space hole retains prescribed conductor potential and true residual", comm);
  ParticleSet particles(mesh);
  auto physics = model();
  physics.species[0].density = 1;
  physics.species[0].macro_weight = .001;
  physics.species[0].inflow_tags = {50};
  particles.configure(physics);
  particles.inject_sources(field, .1, 1);
  bool outer = true;
  for (const auto &p : particles.born) {
    bool on_outer = false;
    for (double x : p.x) on_outer = on_outer || std::abs(x) < 1e-12 || std::abs(x - 1) < 1e-12;
    outer = outer && on_outer;
  }
  check(outer && particles.count() > 100, "no free-space births on hole faces", comm);
  if (rank == 0)
    std::cout << "PASS free_space_hole potential_error=" << error << " residual="
              << field.relative_residual << '\n';
}
} // namespace
void verify_defects(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  volatile double nan = std::numeric_limits<double>::quiet_NaN();
  volatile double inf = std::numeric_limits<double>::infinity();
  check(!is_finite(nan) && !is_finite(inf) && is_finite(1) && !(nan < 1) && !(nan > 0) &&
            !is_finite(finite_max(0, nan)), "NaN-safe guards, thresholds and maximum errors", comm);
  MeshOptions options;
  options.periodic = {0, 1, 1};
  auto mesh = distribute(rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{}, comm, options);
  reflection_tests(mesh);
  reflection_scan(mesh);
  early_return_tests(mesh);
  corner_test(comm);
  for (double dt : {.02, .01, .005}) {
    const double error = bounce_energy(mesh, dt);
    check(error < .6 * dt * dt, "bouncing particle total energy is O(dt^2)", comm);
    if (rank == 0) std::cout << "PASS bounce_energy dt=" << dt << " max_error=" << error << '\n';
  }
  translated_walk(comm);
  unresolved_walk(comm);
  free_space_hole(comm);
  if (rank == 0) std::cout << "DEFECT VERIFICATIONS PASSED\n";
}
} // namespace ps
