#include "run_report.hpp"
#include "talus/parallel.hpp"
#include "talus/options.hpp"
#include "talus/balance.hpp"
#include "talus/output.hpp"
#include "talus/particle_kernels.hpp"
#include "talus/phases.hpp"
#include <algorithm>
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <numeric>

namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int good = ok ? 1 : 0, all = 0;
  MPI_Allreduce(&good, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all != 0, "Verification failed: " + message);
}
Mesh test_mesh(int n, MPI_Comm comm, bool solid = true, double amplitude = 0, double grading = 1) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return distribute(rank == 0 ? make_slab(n, amplitude, grading, solid) : RawMesh{}, comm);
}
// Degree-2 exact tetrahedral quadrature (positive weights).
constexpr double qa = .5854101966249685, qb = .1381966011250105;
V3 quadrature_point(const Cell &c, int k) {
  V3 x{};
  for (int i = 0; i < 4; ++i)
    x = x + (i == k ? qa : qb) * c.x[i];
  return x;
}
double exact_phi(const V3 &x) {
  return std::cos(pi * x[0]) * std::cos(pi * x[1]) * std::sin(pi * x[2]);
}
V3 exact_e(const V3 &x) {
  return {pi * std::sin(pi * x[0]) * std::cos(pi * x[1]) * std::sin(pi * x[2]),
          pi * std::cos(pi * x[0]) * std::sin(pi * x[1]) * std::sin(pi * x[2]),
          -pi * std::cos(pi * x[0]) * std::cos(pi * x[1]) * std::cos(pi * x[2])};
}
std::array<double, 2> manufactured(int n, MPI_Comm comm) {
  auto m = test_mesh(n, comm, false);
  Field f(m);
  for (const auto &c : m.cells) {
    std::array<double, 4> load{};
    for (int q = 0; q < 4; ++q) {
      const auto x = quadrature_point(c, q);
      for (int i = 0; i < 4; ++i)
        load[i] += .25 * c.volume * (i == q ? qa : qb) * 3 * pi * pi * exact_phi(x);
    }
    f.add(c, load);
  }
  f.assemble_load();
  f.solve();
  double p_error = 0, e_error = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int q = 0; q < 4; ++q) {
      const auto &c = m.cells[ci];
      const V3 x = quadrature_point(c, q);
      double p = 0;
      for (int i = 0; i < 4; ++i)
        p += (i == q ? qa : qb) * f.potential[c.node[i]];
      const auto error = f.electric[ci] - exact_e(x);
      p_error += .25 * c.volume * std::pow(p - exact_phi(x), 2);
      e_error += .25 * c.volume * dot(error, error);
    }
  check(f.relative_residual < 1e-9, "manufactured Poisson residual", comm);
  return {std::sqrt(global_sum(p_error, comm)), std::sqrt(global_sum(e_error, comm))};
}
void single_particle(ParticleSet &p, const V3 &x, const V3 &v, double charge = 1) {
  // Find an unambiguous owner using the stable global cell ID, including face/edge initial
  // positions.
  long long best = std::numeric_limits<long long>::max(), global = best;
  int local = -1;
  for (std::size_t i = 0; i < p.mesh.cells.size(); ++i) {
    const auto &c = p.mesh.cells[i];
    const auto l = c.barycentric(x);
    if (c.material == 1 && *std::min_element(l.begin(), l.end()) >= -1e-12 && c.id < best) {
      best = c.id;
      local = static_cast<int>(i);
    }
  }
  MPI_Allreduce(&best, &global, 1, MPI_LONG_LONG, MPI_MIN, p.mesh.comm);
  require(global < std::numeric_limits<long long>::max(), "Test particle has no containing cell");
  // Every rank needs the species: the particle may migrate.
  auto &species = p.physics.species;
  const auto found = std::find_if(species.begin(), species.end(),
                                  [&](const Species &s) { return s.charge == charge && s.mass == 1; });
  const int index = static_cast<int>(found - species.begin());
  if (found == species.end()) {
    species.emplace_back();
    species.back().charge = charge;
  }
  if (best == global) {
    Particle a;
    a.x = x;
    a.v = v;
    a.cell = local;
    a.species = index;
    p.particles.push_back(a);
  }
}
void linear_field(MPI_Comm comm) {
  auto m = test_mesh(4, comm, false);
  Field f(m, 1, [](const Node &node) { return node.x[2]; });
  f.assemble_load();
  f.solve();
  double err = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    err = finite_max(err, std::abs(f.potential[i] - m.nodes[i].x[2]));
  for (const auto &e : f.electric)
    err = finite_max(err, norm(e - V3{0, 0, -1}));
  check(global_max(err, comm) < 1e-9, "linear field and nonzero Dirichlet lifting", comm);
  ParticleSet p(m);
  single_particle(p, {.311, .427, .72}, {.02, .03, .04});
  const double dt = .03;
  p.kick(f, .5 * dt);
  p.drift(dt);
  p.kick(f, .5 * dt);
  double trajectory = 0;
  for (const auto &a : p.particles) {
    trajectory =
        finite_max(norm(a.x - V3{.311 + .02 * dt, .427 + .03 * dt, .72 + .04 * dt - .5 * dt * dt}),
                 norm(a.v - V3{.02, .03, .04 - dt}));
  }
  check(p.count() == 1 && global_max(trajectory, comm) < 1e-10,
        "constant acceleration kick/drift/kick", comm);
}
void dielectric_sheet(MPI_Comm comm) {
  const double sigma = .7, eps = 4, h = .35, v = sigma / (eps / h + 1 / (1 - h));
  auto m = test_mesh(6, comm, true, 0, 1.8);
  Field f(m, eps);
  ParticleSet p(m);
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci) {
    const auto &c = m.cells[ci];
    if (c.material != 1)
      continue;
    for (int face = 0; face < 4; ++face)
      if (c.boundary[face] == 30)
        for (int i = 0; i < 4; ++i)
          if (i != face)
            p.surface[ci][face][i] = sigma * c.area(face) / 3;
  }
  p.deposit(f);
  f.solve();
  double err = 0, eerr = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    double z = m.nodes[i].x[2], phi = z <= h ? v * z / h : v * (1 - z) / (1 - h);
    err = finite_max(err, std::abs(f.potential[i] - phi));
  }
  for (std::size_t i = 0; i < m.cells.size(); ++i)
    eerr = finite_max(
        eerr, norm(f.electric[i] - V3{0, 0, m.cells[i].material == 2 ? -v / h : v / (1 - h)}));
  check(std::abs(p.surface_charge() - sigma) < 1e-12, "surface charge integral", comm);
  check(global_max(err, comm) < 2e-9 && global_max(eerr, comm) < 2e-8,
        "dielectric sheet potential, both E sides, sign of jump", comm);
  const double maximum = global_max(err, comm);
  if (m.rank == 0)
    std::cout << "dielectric_sheet phi_max=" << maximum << '\n';
}
// Two dielectrics of different permittivity under a vacuum gap. The exact
// potential is linear in each layer, so P1 elements reproduce it.
void layered_dielectric(MPI_Comm comm) {
  // The slab interface is at .35; half of the solid gets its own tag.
  constexpr double contact_height = .175;
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make_slab(8, 0, 1);
    for (auto &c : raw.cells) {
      double z = 0;
      for (auto v : c.v) z += raw.points[v][2] / 4;
      if (z < contact_height) c.material = 3;
    }
  }
  const auto m = distribute(raw, comm);
  bool refused = false;
  try {
    Field unlisted(m, 4);
  } catch (const std::exception &) {
    refused = true;
  }
  check(refused, "a volume tag without a permittivity is refused", comm);
  FieldOptions options;
  options.material_epsilon = {9};
  Field f(m, 4, [](const Node &node) { return node.boundary == 11 ? 1. : 0.; }, options);
  ParticleSet p(m);
  p.deposit(f);
  f.solve();
  const double flux = 1 / (contact_height / 9 + contact_height / 4 + .65);
  double error = 0;
  int contact = 0, contact_faces = 0, surface = 0;
  for (std::size_t i = 0; i < m.cells.size(); ++i) {
    const auto &c = m.cells[i];
    const double eps = c.material == 3 ? 9 : c.material == 2 ? 4 : 1;
    error = finite_max(error, norm(f.electric[i] - V3{0, 0, -flux / eps}));
    for (int face = 0; face < 4; ++face) {
      if (c.boundary[face] == 30) ++surface;
      bool plane = true;
      for (int k = 0; k < 4; ++k)
        plane = plane && (k == face || std::abs(c.x[k][2] - contact_height) < 1e-12);
      contact_faces += plane;
      if (plane && c.boundary[face] != 0) ++contact;
    }
  }
  check(global_max(error, comm) < 1e-9 && std::abs(f.energy() - .5 * flux) < 1e-9,
        "layered dielectrics carry one displacement and their own field", comm);
  check(global_sum(contact, comm) == 0 && global_sum(contact_faces, comm) == 4 * 8 * 8 &&
            global_sum(surface, comm) == 4 * 8 * 8,
        "dielectrics in contact have no surface between them", comm);
  if (rank == 0) std::cout << "PASS layered_dielectric\n";
}
std::array<double, 2> curved_interface(int n, MPI_Comm comm) {
  auto m = test_mesh(n, comm, true, .12, 1.4);
  Field f(m, 4, [](const Node &node) { return node.x[2] * node.x[2]; });
  for (const auto &c : m.cells) {
    std::array<double, 4> load{};
    load.fill(-2 * f.epsilon(c) * c.volume / 4);
    if (c.material == 1)
      for (int face = 0; face < 4; ++face)
        if (c.boundary[face] == 30) {
          // phi=z^2: sigma = (epsilon_s-epsilon_p) grad(phi).n_s->p.
          const auto normal = -1. * c.outward(face);
          std::array<double, 4> sigma{};
          double sum = 0;
          for (int i = 0; i < 4; ++i)
            if (i != face) {
              sigma[i] = (f.eps_solid - 1) * 2 * c.x[i][2] * normal[2];
              sum += sigma[i];
            }
          for (int i = 0; i < 4; ++i)
            if (i != face)
              load[i] += c.area(face) * (sum + sigma[i]) / 12;
        }
    f.add(c, load);
  }
  f.assemble_load();
  f.solve();
  double ep = 0, es = 0, area = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci) {
    const auto &c = m.cells[ci];
    for (int q = 0; q < 4; ++q) {
      const auto x = quadrature_point(c, q);
      double phi = 0;
      for (int i = 0; i < 4; ++i)
        phi += (i == q ? qa : qb) * f.potential[c.node[i]];
      ep += .25 * c.volume * std::pow(phi - x[2] * x[2], 2);
    }
    if (c.material == 1)
      for (int face = 0; face < 4; ++face)
        if (c.boundary[face] == 30) {
          V3 x{};
          for (int i = 0; i < 4; ++i)
            if (i != face)
              x = x + (1. / 3) * c.x[i];
          const double error = dot(f.electric[ci] - V3{0, 0, -2 * x[2]}, c.outward(face));
          es += c.area(face) * error * error;
          area += c.area(face);
        }
  }
  return {std::sqrt(global_sum(ep, comm)),
          std::sqrt(global_sum(es, comm) / global_sum(area, comm))};
}
void tracing(MPI_Comm comm) {
  auto m = test_mesh(8, comm);
  ParticleSet p(m);
  single_particle(p, {.123, .234, .81}, {.4, .2, -1}, -1);
  p.drift(.8);
  check(p.count() == 0 && std::abs(p.surface_charge() + 1) < 1e-12,
        "dielectric interception and charge transfer", comm);
  V3 moment{};
  for (std::size_t c = 0; c < m.cells.size(); ++c)
    for (const auto &face : p.surface[c])
      for (int i = 0; i < 4; ++i)
        moment = moment + face[i] * m.cells[c].x[i];
  V3 total{};
  MPI_Allreduce(moment.data(), total.data(), 3, MPI_DOUBLE, MPI_SUM, comm);
  check(norm(total - V3{-(.123 + .4 * .46), -(.234 + .2 * .46), -.35}) < 1e-10,
        "barycentric hit position (no endpoint deposition)", comm);
  Field f(m);
  p.deposit(f);
  f.solve();
  check(std::abs(f.load_sum() + 1) < 1e-12 && f.energy() > 0,
        "absorbed charge feeds back into field", comm);
  ParticleSet reflected(m);
  single_particle(reflected, {.13, .27, .8}, {2.1, -1.7, 0});
  reflected.drift(1);
  double error = 0;
  for (const auto &a : reflected.particles)
    error = finite_max(error, norm(a.x - V3{.23, .57, .8}));
  check(reflected.count() == 1 && global_max(error, comm) < 1e-9,
        "multiple reflections and cross-rank flight", comm);
  if (m.size > 1)
    check(global_sum(static_cast<double>(p.migrations + reflected.migrations), comm) > 0,
          "MPI particle migration exercised", comm);
  ParticleSet escaped(m);
  single_particle(escaped, {.2, .3, .8}, {0, 0, 1});
  escaped.drift(.4);
  check(escaped.count() == 0 && std::abs(global_sum(escaped.electrode_charge, comm) - 1) < 1e-12,
        "fixed electrode absorption", comm);
  ParticleSet edge(m);
  single_particle(edge, {.5, .5, .75}, {0, 0, -1});
  edge.drift(.6);
  check(edge.count() == 0 && std::abs(edge.surface_charge() - 1) < 1e-12,
        "trajectory through tetrahedral edges/vertices", comm);
}
// The columns hold what is put in, wherever a particle goes, and take the records of lost particles again.
void particle_columns(MPI_Comm comm) {
  auto rng = Random::initial(5, 0, 0);
  const auto made = [&](std::uint64_t id) {
    Particle p;
    p.id = id;
    p.random_state = {id, ~id};
    p.x = {rng.uniform(), rng.uniform(), rng.uniform()};
    p.v = {rng.uniform(), -rng.uniform(), rng.uniform()};
    p.weight = rng.uniform();
    p.cell = static_cast<int>(rng.uniform() * (1 << ParticleStore::cell_bits));
    p.species = static_cast<int>(id % (1 << ParticleStore::species_bits));
    p.end_kick = id % 3 ? .5 : .25 * rng.uniform();
    return p;
  };
  const auto same = [](const std::vector<Particle> &a, const std::vector<Particle> &b) {
    return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Particle)) == 0;
  };
  ParticleStore store;
  store.end_kick = .5;
  std::vector<Particle> expected;
  std::uint64_t next = 0;
  bool good = true;
  std::size_t most = 0;
  for (int round = 0; round < 50; ++round) {
    for (int i = 0; i < 700; ++i) {
      expected.push_back(made(next++));
      store.push_back(expected.back());
    }
    most = std::max(most, store.size());
    good = good && same(store.list(), expected);
    // Particles leave one by one and in runs.
    std::vector<std::array<std::size_t, 2>> kept;
    std::vector<Particle> rest;
    for (std::size_t i = 0; i < expected.size();) {
      const auto end = std::min(expected.size(), i + 1 + static_cast<std::size_t>(20 * rng.uniform()));
      if (rng.uniform() < .5) {
        kept.push_back({i, end});
        rest.insert(rest.end(), expected.begin() + i, expected.begin() + end);
      } else
        for (auto j = i; j < end; ++j) store.release(store.tag[j]);
      i = end;
    }
    store.keep(kept);
    expected = rest;
    good = good && same(store.list(), expected);
    std::vector<std::uint32_t> order(expected.size());
    std::iota(order.begin(), order.end(), 0);
    for (std::size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[static_cast<std::size_t>(i * rng.uniform())]);
    for (std::size_t i = 0; i < order.size(); ++i) expected[i] = rest[order[i]];
    store.arrange(order);
    good = good && same(store.list(), expected);
  }
  check(good, "particles change in their columns", comm);
  check(store.records() == most, "records of lost particles are not used again", comm);
}
// Scalar and vector kernels agree bit by bit: walls, periodic and rank boundaries, a dielectric, sorted and
// unsorted particles, with and without a magnetic field. So do the closing kick on its own and the one on the
// way of the next step. The field is prescribed, since a parallel solve is not reproducible to the last bit.
void kernel_agreement(MPI_Comm comm) {
  struct Result {
    std::vector<Particle> particles;
    std::vector<FaceLoad> load;
    std::vector<double> sums;
    std::vector<int> crossings;
  };
  const auto same = [](const auto &a, const auto &b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
  };
  MeshOptions options;
  options.periodic = {1, 1, 0};
  int rank;
  MPI_Comm_rank(comm, &rank);
  const auto m = distribute(rank == 0 ? make_slab(8, .08, 1.5, true) : RawMesh{}, comm, options);
  Field f(m);
  for (std::size_t c = 0; c < m.cells.size(); ++c) {
    const double id = static_cast<double>(m.cells[c].id);
    f.electric[c] = {std::sin(id), std::cos(2 * id), .5 * std::sin(3 * id)};
  }
  std::uint64_t crossings = 0, migrations = 0;
  long long hits = 0;
  for (const double magnetic : {0., 3.}) {
    ParticleSet start(m);
    start.initialize(5, 1, 25, .2, 17);
    auto physics = start.physics;
    physics.magnetic = {0, .5 * magnetic, magnetic};
    Result result[4];
    for (int variant = 0; variant < 4; ++variant) {
      allow_vector_kernels(variant % 2 == 1);
      const bool deferred = variant / 2 == 1;
      ParticleSet p(m);
      p.configure(physics);
      p.particles = start.particles;
      auto &r = result[variant];
      const auto keep = [&](const std::array<double, 2> &sums) { r.sums.insert(r.sums.end(), sums.begin(), sums.end()); };
      for (int step = 0; step < 4; ++step) {
        p.advance(f, .06, step);
        if (deferred && step > 0) keep(p.finished); // of the step before
        // Some lack less than half a step, like those that were born on the way.
        p.particles.modify([](Particle &a) { a.end_kick *= a.id % 5 ? 1 : .3; });
        for (const int crossed : p.crossings) crossings += static_cast<std::uint64_t>(crossed);
        r.crossings.insert(r.crossings.end(), p.crossings.begin(), p.crossings.end());
        p.deposit(f);
        if (step == 1) p.sort_by_cell();
        if (!deferred || step == 3) keep(p.finish_step_share(f));
        r.load.insert(r.load.end(), f.plasma_load.begin(), f.plasma_load.end());
      }
      for (const auto &c : p.surface) r.load.insert(r.load.end(), c.begin(), c.end());
      r.particles = p.particles.list();
      migrations += p.migrations;
      hits += p.dielectric_hits;
    }
    for (int variant = 1; variant < 4; ++variant) {
      const auto &a = result[0], &b = result[variant];
      const std::string name = variant == 2 ? "one pass for both kicks " : "vector kernels ";
      check(same(a.particles, b.particles), (name + "move the particles as the scalar code"), comm);
      check(same(a.crossings, b.crossings), (name + "count the crossed cells as the scalar code"), comm);
      check(same(a.load, b.load), (name + "deposit as the scalar code"), comm);
      check(same(a.sums, b.sums), (name + "sum charge and energy as the scalar code"), comm);
    }
  }
  // What is born takes another way through drift than what was at rest; both count the cells that they crossed.
  std::vector<int> counted[2];
  for (const bool born : {false, true}) {
    ParticleSet p(m);
    p.initialize(5, 1, 25, .2, 17);
    if (born) {
      for (const auto &a : p.particles) {
        p.born.emplace_back(a, V3{});
        p.born.back().remaining = .06;
      }
      p.particles.clear();
    }
    p.drift(.06);
    counted[born] = p.crossings;
  }
  check(counted[0] == counted[1], "births and particles at rest count the crossed cells alike", comm);
  check(global_sum(static_cast<double>(crossings), comm) > 0 && global_sum(static_cast<double>(hits), comm) > 0 &&
            (m.size == 1 || global_sum(static_cast<double>(migrations), comm) > 0),
        "kernel comparison exercised crossings, walls and migration", comm);
  // Both refuse a damaged particle.
  const auto refused = [&](auto &&damage, auto &&use) {
    ParticleSet p(m);
    p.initialize(1, 1, 25, .2, 17);
    if (p.particles.empty()) return true;
    p.particles.assign({p.particles[0]});
    try {
      p.particles.modify(damage);
      use(p);
    } catch (const std::exception &) {
      return true;
    }
    return false;
  };
  const double infinity = std::numeric_limits<double>::infinity();
  const auto move = [&](ParticleSet &p) { p.drift(.01, &f); };
  const auto deposit = [&](ParticleSet &p) { p.deposit(f); };
  const auto finish = [&](ParticleSet &p) {
    p.unfinished = true; // the kick needs the cell
    p.finish_step(f);
  };
  bool strict = true;
  for (int vector = 0; vector < 2; ++vector) {
    allow_vector_kernels(vector == 1);
    if (m.size > 1) break; // the ranks that accept would wait for the one that refuses
    for (const int bad : {-1, 1000000}) {
      strict = strict && refused([bad](Particle &a) { a.cell = bad; }, move);
      strict = strict && refused([bad](Particle &a) { a.cell = bad; }, deposit);
      strict = strict && refused([bad](Particle &a) { a.cell = bad; }, finish);
    }
    for (const int bad : {-1, 2, 8}) {
      strict = strict && refused([bad](Particle &a) { a.species = bad; }, move);
      // The scalar deposition, also that of several threads, trusts the species.
      if (vector_kernels() && thread_count() == 1) strict = strict && refused([bad](Particle &a) { a.species = bad; }, deposit);
      strict = strict && refused([bad](Particle &a) { a.species = bad; }, finish);
    }
    strict = strict && refused([](Particle &a) { a.x[2] += .5; }, move);
    strict = strict && refused([](Particle &a) { a.x[2] += .5; }, deposit);
    strict = strict && refused([](Particle &a) { a.remaining = .1; }, finish);
    strict = strict && refused([=](Particle &a) { a.v[0] = infinity; }, finish);
  }
  allow_vector_kernels(true);
  check(strict, "kernels refuse invalid particles", comm);
  if (rank == 0)
    std::cout << "PASS particle_kernels " << kernel_name() << " against scalar\n";
}
// A long photoelectron run adds the same three charges 1e9 times; the plain double kept as a
// reference shows that this sequence does drift.
void charge_ledger_rounding(MPI_Comm comm) {
  constexpr double photoelectron = 2.2411260201166545e-6, electron = 8.964504080466618e-06;
  constexpr int events = 2000000;
  ChargeSum sum = 2.75;
  double plain = 2.75;
  for (int i = 0; i < events; ++i) {
    sum += photoelectron;
    plain += photoelectron;
    if (i % 5 == 0) {
      sum -= electron;
      plain -= electron;
    }
  }
  const double exact = 2.75 + (events * photoelectron - events / 5 * electron);
  check(std::abs(plain - exact) > 1e-11 && std::abs(sum - exact) < 1e-14,
        "charge ledger does not accumulate rounding", comm);
}
void coupled_pic(MPI_Comm comm, const std::string &directory) {
  auto m = test_mesh(4, comm, true, .08, 1.5);
  Field f(m);
  ParticleSet p(m);
  p.initialize(6, 1, 100, .2, 111);
  const double q0 = p.plasma_charge();
  const auto n0 = p.count();
  p.deposit(f);
  f.solve();
  check(std::abs(f.load_sum() - q0) < 1e-12, "quiet start deposition", comm);
  for (int step = 0; step < 15; ++step) {
    p.kick(f, .003);
    p.drift(.006);
    p.deposit(f);
    f.solve();
    p.kick(f, .003);
  }
  const double defect =
      p.plasma_charge() + p.surface_charge() + global_sum(p.electrode_charge, comm) - q0;
  check(std::abs(defect) < 1e-12, "full PIC charge ledger", comm);
  check(std::abs(f.load_sum() - p.plasma_charge() - p.surface_charge()) < 1e-12,
        "nodal deposited charge", comm);
  check(global_sum(static_cast<double>(p.dielectric_hits), comm) > 0 && p.count() < n0,
        "curved-interface PIC absorption", comm);
  check(f.energy() > 0 && is_finite(p.kinetic_energy()),
        "nontrivial self-consistent PIC fields", comm);
  write_output(m, f, p, directory + "/io", 15);
  const double q = p.surface_charge(), u = f.energy(), k = p.kinetic_energy();
  const auto count = p.count();
  if (m.rank == 0)
    std::cout << std::setprecision(17) << "pic_signature particles=" << count << " q_surface=" << q
              << " field_energy=" << u << " kinetic_energy=" << k << " defect=" << defect << '\n';
}
// The logs add up shares of the ranks: together they must be the whole.
void logged_sums(MPI_Comm comm) {
  auto m = test_mesh(4, comm, true, .08, 1.5);
  Field f(m);
  ParticleSet p(m);
  p.initialize(6, 1, 100, .2, 111);
  p.deposit(f);
  f.solve();
  StepRecord record;
  for (std::uint64_t step = 1; step <= 5; ++step) {
    p.advance_and_deposit(f, .01, step);
    f.solve();
    const auto finished = p.finish_step_share(f);
    record.sums.plasma_charge = finished[0];
    record.sums.kinetic_energy = finished[1];
  }
  const RunOptions options;
  measure({options, m, f, p, 0, {}}, record);
  record.seconds.solve = m.rank;
  StepReduction reduction(comm);
  reduction.start(std::move(record));
  const auto all = reduction.finish();
  const double count = static_cast<double>(p.count()), plasma = p.plasma_charge(), surface = p.surface_charge(),
               electrode = global_sum(p.electrode_charge, comm), load = f.load_sum(), energy = f.energy(),
               kinetic = p.kinetic_energy(), absorbed = global_sum(p.absorbed_energy, comm);
  bool good = reduction.finish() == std::nullopt;
  if (m.rank == 0) {
    const auto compare = [&](const char *name, double logged, double direct) {
      const bool same = direct != 0 && std::abs(logged - direct) < 1e-12 * (1 + std::abs(direct));
      if (!same) std::cout << "logged " << name << '=' << logged << ", not " << direct << '\n';
      good &= same;
    };
    const auto &sums = all->sums;
    double events = 0; // the charge that the surfaces have taken since the start, by tag, species and event
    for (std::size_t j = 0; j < all->surface.size() / 4; ++j) {
      const auto event = j % surface_event_count;
      const bool emitted = event == secondary_event || event == photo_event || event == thermal_event;
      const double sign = event == absorbed_event ? 1 : emitted ? -1 : 0;
      events += sign * all->surface[4 * j + 3];
    }
    compare("particles", sums.particles, count);
    compare("plasma charge", sums.plasma_charge, plasma);
    compare("surface charge", sums.surface_charge, surface);
    compare("electrode charge", sums.electrode_charge, electrode);
    compare("deposited charge", sums.deposited_charge, load);
    compare("field energy", sums.field_energy, energy);
    compare("kinetic energy", sums.kinetic_energy, kinetic);
    compare("absorbed energy", sums.absorbed_energy, absorbed);
    compare("charge of the events", events, surface + electrode);
    good &= all->seconds.solve == m.size - 1; // the slowest rank
  }
  check(good, "the logs hold the sums over the ranks", comm);
}
std::array<double, 5> balance_pic(MPI_Comm comm, const std::string &directory, bool enabled) {
  auto m = test_mesh(6, comm, true, .08, 1.5);
  Field f(m, 4, [](const Node &node) { return node.boundary == 10 ? -.1 : .2; });
  ParticleSet p(m);
  p.initialize(8, 1, 100, .2, 111);
  p.deposit(f);
  f.solve();
  const double q0 = p.plasma_charge();
  int changes = 0;
  for (int step = 1; step <= 20; ++step) {
    p.kick(f, .003);
    p.drift(.006);
    p.deposit(f);
    f.solve();
    p.kick(f, .003);
    if (!enabled || step % 5 != 0 || step == 20)
      continue;
    // Changing relative costs exercises migration in both directions, while the
    // physical problem is identical to the reference run.
    BalanceOptions options;
    options.cell_weight = step == 10 ? 32 : 1;
    options.threshold = 1;
    options.min_improvement = 0;
    const auto count = p.count();
    const double surface = p.surface_charge(), charge = p.plasma_charge(), energy = f.energy();
    const auto matrix = f.system;
    const auto solver = f.ksp;
    Vec old_phi, old_load;
    PS_PETSC(VecDuplicate(f.phi, &old_phi));
    PS_PETSC(VecCopy(f.phi, old_phi));
    f.assemble_load();
    PS_PETSC(VecDuplicate(f.load, &old_load));
    PS_PETSC(VecCopy(f.load, old_load));
    if (step == 5)
      write_output(m, f, p, directory + "/balance_before", step);
    const auto result = rebalance(m, p, f, options);
    changes += result.changed ? 1 : 0;
    check(m.size == 1 || (result.changed && result.moved_cells > 0 && result.moved_particles > 0),
          "repartition moves cells and particles", comm);
    check(result.after.work_imbalance <= result.before.work_imbalance,
          "repartition reduces predicted peak work", comm);
    check(count == p.count() && std::abs(p.surface_charge() - surface) < 1e-12 &&
              std::abs(p.plasma_charge() - charge) < 1e-12 && std::abs(f.energy() - energy) < 1e-12,
          "repartition preserves charge, particle count and field energy", comm);
    PetscBool same = PETSC_FALSE;
    PS_PETSC(VecEqual(f.phi, old_phi, &same));
    check(same && matrix == f.system && solver == f.ksp,
          "repartition preserves field solution, matrix and KSP", comm);
    p.deposit(f);
    f.assemble_load();
    PS_PETSC(VecAXPY(old_load, -1., f.load));
    double defect;
    PS_PETSC(VecNorm(old_load, NORM_INFINITY, &defect));
    check(defect < 1e-12, "all nodal surface/particle loads survive repartition", comm);
    if (step == 5)
      write_output(m, f, p, directory + "/balance_after", step);
    if (step == 10) {
      Field rebuilt(m, 4, [](const Node &node) { return node.boundary == 10 ? -.1 : .2; });
      p.deposit(rebuilt);
      rebuilt.solve();
      PS_PETSC(VecAXPY(old_phi, -1., rebuilt.phi));
      PS_PETSC(VecNorm(old_phi, NORM_INFINITY, &defect));
      check(defect < 1e-9, "fixed DOF ownership also permits field reconstruction", comm);
    }
    PS_PETSC(VecDestroy(&old_phi));
    PS_PETSC(VecDestroy(&old_load));
    options.threshold = 100;
    check(!rebalance(m, p, f, options).changed, "imbalance threshold suppresses migration", comm);
    if (m.rank == 0)
      std::cout << "balance_step=" << step << " work_before=" << result.before.work_imbalance
                << " work_after=" << result.after.work_imbalance
                << " moved_cells=" << result.moved_cells
                << " moved_particles=" << result.moved_particles << '\n';
  }
  check(!enabled || m.size == 1 || changes == 3, "repeated in-flight simulation repartition", comm);
  check(std::abs(p.plasma_charge() + p.surface_charge() + global_sum(p.electrode_charge, comm) -
                 q0) < 1e-12,
        "PIC charge ledger after repeated repartition", comm);
  write_output(m, f, p, directory + (enabled ? "/balanced" : "/unbalanced"), 20);
  return {static_cast<double>(p.count()), p.surface_charge(), f.energy(), p.kinetic_energy(),
          global_sum(static_cast<double>(p.dielectric_hits), comm)};
}
// The least load that the busiest rank can have if every rank gets consecutive cells, from all possible cuts.
double least_peak(const std::vector<double> &loads, int ranks) {
  std::vector<double> sum(loads.size() + 1);
  std::partial_sum(loads.begin(), loads.end(), sum.begin() + 1);
  auto peak = sum; // when one rank has the first cells
  for (int r = 2; r <= ranks; ++r)
    for (std::size_t end = sum.size(); end-- > 0;)
      for (std::size_t cut = 0; cut < end; ++cut)
        peak[end] = std::min(peak[end], std::max(peak[cut], sum[end] - sum[cut]));
  return peak.back();
}
void best_cuts(MPI_Comm comm) {
  auto m = test_mesh(4, comm);
  Field f(m);
  ParticleSet p(m);
  p.initialize(8, 1, 100, .2, 111);
  // Particles in one part of the box, which have crossed different numbers of cells.
  const auto outside = [](const Particle &a) { return a.x[0] > .3 + .5 * a.x[1] * a.x[2]; };
  auto inside = p.particles.list();
  inside.erase(std::remove_if(inside.begin(), inside.end(), outside), inside.end());
  p.particles.assign(inside);
  p.drift(.05);
  BalanceOptions options;
  options.threshold = 1;
  options.min_improvement = 0;
  for (const double weight : {.1, 1., 7.}) {
    options.cell_weight = weight;
    std::vector<double> loads(m.global_cells);
    for (std::size_t c = 0; c < m.cells.size(); ++c)
      loads[m.cells[c].order] = weight + options.particle_weight * options.walk_weight * p.crossings[c];
    for (const auto &a : p.particles) loads[m.cells[a.cell].order] += options.particle_weight;
    MPI_Allreduce(MPI_IN_PLACE, loads.data(), static_cast<int>(loads.size()), MPI_DOUBLE, MPI_SUM, comm);
    const double total = std::accumulate(loads.begin(), loads.end(), 0.), least = least_peak(loads, m.size);
    rebalance(m, p, f, options);
    const auto result = load_stats(m, p, options);
    check(std::abs(result.total_work - total) < 1e-9 * total && result.max_work > .999999 * least &&
              result.max_work < least + 2e-3 * total / m.size,
          "another partition gives the busiest rank less work", comm);
  }
}
// Each particle must arrive once, as it was, at the rank that gets its cell, however many travel at a time.
void hand_over_in_parts(MPI_Comm comm) {
  auto m = test_mesh(4, comm);
  ParticleSet p(m);
  p.initialize(5, 1, 25, .5, 111);
  p.particles.end_kick = .1;
  p.particles.modify([](Particle &a) { a.end_kick = a.id % 3 ? .1 : .2 * a.weight + a.x[0]; });
  // All particles on the first rank, with the numbers that their cells have in the whole mesh.
  const auto gathered = [&](const ParticleStore &store, const std::vector<PetscInt> &cuts) {
    std::vector<std::vector<Particle>> to(m.size);
    for (auto a : store) {
      a.cell = a.cell < cuts[m.rank + 1] - cuts[m.rank] ? a.cell + static_cast<int>(cuts[m.rank]) : -1;
      to[0].push_back(a);
    }
    auto all = exchange_records(std::move(to), comm);
    std::sort(all.begin(), all.end(), [](const Particle &a, const Particle &b) { return a.id < b.id; });
    return all;
  };
  const auto same = [](const Particle &a, const Particle &b) {
    return a.id == b.id && a.random_state == b.random_state && a.x == b.x && a.v == b.v && a.weight == b.weight &&
           a.end_kick == b.end_kick && a.cell == b.cell && a.species == b.species;
  };
  const auto before = gathered(p.particles, m.cell_offsets);
  for (const std::size_t part : {1, 10, 1 << 16})
    for (int shape = 0; shape < (m.size < 4 ? 4 : 5); ++shape) {
      // Nearly all cells for the last rank or for the first one, half of the cells for the rank before, or no change.
      std::vector<PetscInt> cuts = m.cell_offsets;
      for (int r = 1; r < m.size; ++r)
        cuts[r] = shape == 0 ? r : shape == 1 ? m.global_cells - m.size + r : shape == 2 ? (cuts[r] + cuts[r + 1]) / 2 : cuts[r];
      auto store = p.particles;
      Mesh old; // with the cuts before the move
      old.comm = comm;
      old.rank = m.rank;
      old.size = m.size;
      old.cell_offsets = m.cell_offsets;
      // Or the second rank gives nearly all to the first one, and gets cells from two others. Some of these particles
      // arrive before enough of its own have left.
      if (shape == 4) {
        const auto rest = m.global_cells - m.size + 4; // from here on one cell for each rank from the fifth on
        const auto with_rest = [&](std::vector<PetscInt> first) {
          for (auto cell = rest; cell <= m.global_cells; ++cell) first.push_back(cell);
          return first;
        };
        old.cell_offsets = with_rest({0, 1, rest - 4, rest - 3});
        cuts = with_rest({0, rest - 5, rest - 2, rest - 1});
        hand_over(store, m, old.cell_offsets);
      }
      const auto first = old.cell_offsets[m.rank];
      old.cells.resize(old.cell_offsets[m.rank + 1] - first);
      for (std::size_t c = 0; c < old.cells.size(); ++c) old.cells[c].order = first + static_cast<PetscInt>(c);
      std::uint64_t expected = 0;
      for (const auto &a : store) expected += first + a.cell < cuts[m.rank] || first + a.cell >= cuts[m.rank + 1];
      const auto size = store.size();
      const auto left = hand_over(store, old, cuts, part);
      const auto after = gathered(store, cuts);
      check(left == expected && std::equal(before.begin(), before.end(), after.begin(), after.end(), same),
            "particles are lost or changed on the way to another rank", comm);
      // The records of those that left are free for the next ones. Those that arrive early get new ones.
      const auto records = shape < 4 ? std::max(size, store.size()) : store.records();
      while (store.size() < records) store.push_back(Particle{});
      check(store.records() == records, "records of particles that have left stay in use", comm);
    }
}
// The cells may move while the closing kick of the step is still due: the particles take along what they lack, also
// those that lack another part of a step than the rest.
void moves_before_kick(MPI_Comm comm) {
  auto m = test_mesh(4, comm), n = test_mesh(4, comm);
  const auto potential = [](const Node &node) { return node.boundary == 10 ? -3. : 2.; };
  Field f(m, 4, potential), g(n, 4, potential);
  ParticleSet due(m), done(n);
  due.initialize(6, 1, 25, .5, 111);
  done.initialize(6, 1, 25, .5, 111);
  BalanceOptions options;
  options.threshold = 1;
  options.min_improvement = 0;
  std::uint64_t moved = 0;
  constexpr int steps = 4;
  for (int step = 1; step <= steps; ++step) {
    for (auto *p : {&due, &done}) {
      p->advance(p == &due ? f : g, .03, step);
      p->particles.modify([](Particle &a) { a.end_kick *= a.id % 3 ? 1 : .3; });
    }
    due.deposit(f);
    f.solve();
    PS_PETSC(VecCopy(f.phi, g.phi));
    g.refresh_mesh();
    done.finish_step(g);
    options.cell_weight = step % 2 ? 1 : 100;
    options.particle_weight = step % 2;
    const auto result = rebalance(m, due, f, options);
    rebalance(n, done, g, options);
    moved += result.moved_particles;
    check(m.cell_offsets == n.cell_offsets && f.electric == g.electric, "the same cells move", comm);
    if (step == steps) due.finish_step(f);
    const auto a = due.particles.list(), b = done.particles.list();
    bool same = a.size() == b.size();
    for (std::size_t i = 0; same && i < a.size(); ++i)
      same = a[i].id == b[i].id && a[i].cell == b[i].cell && a[i].x == b[i].x && (step < steps || a[i].v == b[i].v);
    check(same, "a particle that moves with its cell loses its closing kick", comm);
  }
  check(m.size == 1 || moved > 0, "no particle moved with its cell", comm);
}
// When the cells move during a run, for working times that this test makes up. They are meant in seconds.
void measured_balance(MPI_Comm comm) {
  auto m = test_mesh(6, comm);
  if (m.size == 1) return;
  Field f(m);
  ParticleSet p(m);
  p.initialize(2, 1, 100, .2, 111);
  BalanceOptions options;
  options.particle_weight = 0; // the estimated work is the number of cells
  options.min_improvement = 0;
  rebalance(m, p, f, options, true);
  const auto heavy = m.cell_offsets[m.size - 1]; // the cells that the last rank has now, wherever they go
  const auto after = [&](LoadBalancer &balancer, double seconds) {
    phase_clock().seconds[static_cast<int>(Phase::trace)] += seconds;
    phase_clock().seconds[static_cast<int>(Phase::poisson)] += 1e6 * m.rank; // waiting is not work
    return balancer.check(m, p, f);
  };
  const auto per_cell = [&](LoadBalancer &balancer, double seconds, double seconds_of_heavy) {
    double sum = 0;
    for (const auto &c : m.cells) sum += c.order < heavy ? seconds : seconds_of_heavy;
    return after(balancer, sum);
  };
  phase_clock().seconds.fill(0);
  LoadBalancer balancer(options);
  // Cells move only after some steps that have timed each of them, from zero.
  const auto timed = [&]() {
    return p.cell_seconds == std::vector<double>(m.cells.size(), 0.) && !p.cell_seconds.empty();
  };
  check(!per_cell(balancer, 10, 10).changed && !per_cell(balancer, 10, 10.4).changed && p.cell_seconds.empty(),
        "cells move without need", comm);
  check(!per_cell(balancer, 10, 40).changed && timed(), "cells move before they have been timed", comm);
  auto result = per_cell(balancer, 10, 40);
  check(result.changed && result.before.work_imbalance > 1.3 && result.after.work_imbalance < 1.05,
        "a rank keeps the cells that take it long", comm);
  check(!after(balancer, 1000).changed && p.cell_seconds.empty(), "cells move without need", comm);
  result = per_cell(balancer, 1e-9, 1e-9);
  check(!result.changed && result.before.work_imbalance > 1.07 && p.cell_seconds.empty(),
        "a move costs more than it saves", comm);
  result = per_cell(balancer, 10, 40);
  check(!result.changed && result.before.work_imbalance < 1.05, "the move did not even out the times", comm);
  check(!per_cell(balancer, 10, 10).changed && per_cell(balancer, 10, 10).changed &&
            load_stats(m, p, options).work_imbalance < 1.05,
        "cells that are no longer heavy stay where they are", comm);
  // The last rank works longer than the others whatever it has to do. A move that does not help doubles
  // the time that must be lost before the next one.
  phase_clock().seconds.fill(0);
  LoadBalancer another(options);
  const auto slow_last = [&](double lost, double common = 4) {
    return after(another, common * lost + (m.rank == m.size - 1 ? lost * m.size / (m.size - 1) : 0));
  };
  slow_last(1);
  result = slow_last(1);
  check(result.changed, "a slow rank keeps its cells", comm);
  const auto checks_until_move = [&](double common = 4) {
    const double price = result.seconds;
    rebalance(m, p, f, options, true); // the slow rank has cells to give away again
    int checks = 0;
    do {
      result = slow_last(.75 * price, common);
      ++checks;
    } while (!result.changed && checks < 100);
    return checks;
  };
  for (const int prices : {2, 4, 8, 16, 32, 64, 64})
    check(checks_until_move() == prices * 4 / 3 + 1, "the wait after a useless move is wrong", comm);
  // The next check finds less than half of the excess, and those after it not much more than that.
  check(!slow_last(1e-6 * result.seconds, 10).changed && checks_until_move(8) == 32 * 4 / 3 + 1,
        "the wait after a useful move is wrong", comm);
  // An excess that is more than twice as high does not wait like this, unless the next check no longer finds it.
  double price = result.seconds;
  rebalance(m, p, f, options, true);
  slow_last(1e-3 * price);
  check(!slow_last(2 * price, 1).changed && !slow_last(2 * price).changed && !slow_last(2 * price, 1).changed,
        "a new excess counts too early", comm);
  result = slow_last(2 * price, 1);
  check(result.changed, "a new excess waits as long as the old one", comm);
  // That move can have gone by times that no longer hold, and leave more than it found. Its repair does not wait.
  rebalance(m, p, f, options, true);
  price = result.seconds;
  result = slow_last(2 * price, .1);
  if (!result.changed) result = slow_last(2 * price, .1); // now they have been timed for sure
  check(result.changed, "a move that made it worse is not repaired at once", comm);
  // The wait is 32 prices again. If the loss gets less, more than one interval times the cells before they move.
  slow_last(1e-3 * result.seconds);
  check(!slow_last(20 * result.seconds).changed && timed(), "cells are not timed before they move", comm);
  std::fill(p.cell_seconds.begin(), p.cell_seconds.end(), 1.);
  check(!slow_last(10 * result.seconds).changed && timed(), "times of an earlier interval count again", comm);
  // Within a rank the times of the cells count, where they are known, and the estimate for the rest.
  rebalance(m, p, f, options, true);
  const auto taken = [&](const Cell &c) { return c.order < .9 * m.global_cells ? 1. : 10.; };
  const auto work = [&]() {
    double sum = .5 * m.cells.size(); // this part is not known by cell
    for (const auto &c : m.cells) sum += taken(c);
    return sum;
  };
  p.cell_seconds.clear();
  for (const auto &c : m.cells) p.cell_seconds.push_back(taken(c));
  result = rebalance(m, p, f, options, false, work());
  check(result.changed && result.after.work_imbalance < 1.05 && p.cell_seconds.empty() &&
            global_max(work(), comm) < 1.05 * global_sum(work(), comm) / m.size,
        "the cells that take long do not decide", comm);
  // The estimate alone decides.
  rebalance(m, p, f, options, true);
  options.measured = false;
  LoadBalancer estimating(options);
  check(!per_cell(estimating, 10, 20).changed, "cells move by the measured times", comm);
  phase_clock().seconds.fill(0);
}
void load_balancing(MPI_Comm comm, const std::string &directory) {
  const auto reference = balance_pic(comm, directory, false),
             balanced = balance_pic(comm, directory, true);
  for (std::size_t i = 0; i < reference.size(); ++i)
    check(std::abs(reference[i] - balanced[i]) < 1e-9, "balanced/unbalanced PIC invariance", comm);
  auto m = test_mesh(2, comm);
  Field f(m);
  ParticleSet empty(m);
  BalanceOptions options;
  options.threshold = 1;
  check(!rebalance(m, empty, f, options, true).changed, "empty-particle balanced mesh is stable",
        comm);
  // One very heavy indivisible cell cannot be balanced; do not churn partitions.
  single_particle(empty, {.123, .234, .81}, {0, 0, 0});
  options.particle_weight = 1e6;
  check(!rebalance(m, empty, f, options, true).changed, "indivisible cell obeys minimum gain",
        comm);
  best_cuts(comm);
  hand_over_in_parts(comm);
  moves_before_kick(comm);
  measured_balance(comm);
  if (m.rank == 0)
    std::cout << "PASS load_balancing (migration, persistent surface loads, fixed field, repeated PIC, "
                 "best cuts, measured times)\n";
}
std::array<double, 2> plasma_mode(int n, MPI_Comm comm, const std::string &directory) {
  auto m = test_mesh(n, comm, false);
  Field f(m);
  ParticleSet p(m);
  Physics model;
  Species electron;
  electron.name = "electron";
  electron.density = 0;
  electron.ppc = 0;
  Species ion = electron;
  ion.name = "fixed_ion";
  ion.charge = 1;
  ion.mass = 1e30;
  model.species = {electron, ion};
  p.configure(model);
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int q = 0; q < 4; ++q)
      for (int species = 0; species < 2; ++species) {
        const auto &c = m.cells[ci];
        Particle a;
        a.id = 8 * static_cast<std::uint64_t>(c.id) + 2 * q + species;
        a.cell = static_cast<int>(ci);
        a.species = species;
        a.x = quadrature_point(c, q);
        a.weight = c.volume / 4;
        a.v = {0, 0, species == 0 ? std::sin(2 * pi * a.x[2]) : 0};
        p.particles.push_back(a);
      }
  // A full wavelength has zero integral E and satisfies equal-potential electrodes.
  // A half sine would require a nonzero voltage drop and is not this eigenmode.
  // Displace a cold electron fluid against a fixed, equal quadrature ion background.
  p.drift(.001);
  for (std::size_t i = 0; i < p.particles.size(); ++i) p.particles.set_velocity(i, {});
  p.deposit(f);
  f.solve();
  const auto moment = [&]() {
    double value = 0;
    for (const auto &a : p.particles)
      value += p.charge(a) * a.weight * std::cos(2 * pi * a.x[2]);
    return global_sum(value, comm);
  };
  const double initial = moment(), initial_energy = f.energy();
  double error = 0, energy_error = 0;
  std::ofstream trace;
  if (m.rank == 0) {
    trace.open(directory + "/plasma_oscillation_n" + std::to_string(n) + ".csv");
    require(bool(trace), "Cannot write oscillator trace");
    trace << std::setprecision(17) << "time,charge_mode,cos_time,energy\n";
  }
  const double dt = .04;
  for (int step = 0; step <= 160; ++step) {
    const double mode = moment() / initial, energy = f.energy() + p.kinetic_energy();
    error = finite_max(error, std::abs(mode - std::cos(step * dt)));
    energy_error = finite_max(energy_error, std::abs(energy / initial_energy - 1));
    if (m.rank == 0)
      trace << step * dt << ',' << mode << ',' << std::cos(step * dt) << ',' << energy << std::endl;
    if (step == 160)
      break;
    // Exercise the production API: a kick/drift-only oracle cannot detect a
    // finish_step using E^n instead of the newly solved E^{n+1}.
    p.advance(f, dt, step + 1);
    p.deposit(f);
    f.solve();
    p.finish_step(f);
  }
  if (m.rank == 0) {
    trace.close();
    std::cout << "plasma_n=" << n << " mode_error=" << error
              << " energy_relative_drift=" << energy_error << std::endl;
  }
  check(std::abs(p.plasma_charge()) < 1e-12 && p.surface_charge() == 0 &&
            global_sum(p.electrode_charge, comm) == 0,
        "closed cold plasma charge", comm);
  return {error, energy_error};
}
void plasma_oscillation(MPI_Comm comm, const std::string &directory) {
  const auto coarse = plasma_mode(8, comm, directory), fine = plasma_mode(16, comm, directory);
  check(fine[0] < .04 && coarse[0] / fine[0] > 2.5, "cold plasma mode converges to omega_pe=1",
        comm);
  check(fine[1] < .005, "cold plasma energy drift", comm);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0)
    std::cout << "PASS plasma_oscillation mode_error_coarse=" << coarse[0]
              << " mode_error_fine=" << fine[0] << " energy_relative_drift=" << fine[1] << '\n';
}
void mesh_io(MPI_Comm comm, const std::string &directory) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  bool rejected = false;
  if (rank == 0) {
    std::filesystem::create_directories(directory);
    auto original = make_slab(4, .08, 1.7);
    write_gmsh(original, directory + "/roundtrip.msh");
    raw = read_gmsh(directory + "/roundtrip.msh");
    require(raw.points == original.points && raw.cells.size() == original.cells.size() &&
                raw.faces == original.faces,
            "Gmsh roundtrip changed mesh");
    std::ofstream bad(directory + "/bad.msh");
    bad << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n";
    bad.close();
    try {
      read_gmsh(directory + "/bad.msh");
    } catch (const std::exception &) {
      rejected = true;
    }
  }
  check(rank != 0 || rejected, "unsupported mesh format rejected", comm);
  auto m = distribute(std::move(raw), comm);
  double volume = 0;
  for (const auto &c : m.cells)
    volume += c.volume;
  check(std::abs(global_sum(volume, comm) - 1) < 1e-12, "Gmsh roundtrip volume", comm);
  check(m.size == 1 || m.cells.size() < static_cast<std::size_t>(m.global_cells),
        "mesh is distributed", comm);
}
} // namespace
void verify(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  char path[4096] = "runs/verification";
  PS_PETSC(
      ps::OptionsGetString(nullptr, nullptr, "-verify_directory", path, sizeof(path), nullptr));
  const std::string directory = path;
  PetscBool balance_only = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, "-verify_balance_only", &balance_only, nullptr));
  if (balance_only) {
    load_balancing(comm, directory);
    return;
  }
  PetscBool plasma_only = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, "-verify_plasma_only", &plasma_only, nullptr));
  if (plasma_only) {
    if (rank == 0)
      std::filesystem::create_directories(directory);
    plasma_oscillation(comm, directory);
    return;
  }
  mesh_io(comm, directory);
  if (rank == 0)
    std::cout << "PASS mesh_io\n";
  linear_field(comm);
  if (rank == 0)
    std::cout << "PASS linear_field_and_pusher\n";
  dielectric_sheet(comm);
  layered_dielectric(comm);
  if (rank == 0)
    std::cout << "PASS dielectric_sheet\n";
  auto coarse = manufactured(4, comm), medium = manufactured(8, comm),
       fine = manufactured(16, comm);
  const double phi_order = std::log(medium[0] / fine[0]) / std::log(2.),
               e_order = std::log(medium[1] / fine[1]) / std::log(2.);
  check(phi_order > 1.7 && e_order > .85 && coarse[0] > medium[0] && medium[0] > fine[0],
        "P1 potential/E convergence", comm);
  if (rank == 0)
    std::cout << std::setprecision(12) << "PASS manufactured phi_errors=" << coarse[0] << ','
              << medium[0] << ',' << fine[0] << " E_errors=" << coarse[1] << ',' << medium[1] << ','
              << fine[1] << " orders=" << phi_order << ',' << e_order << '\n';
  const auto surface_coarse = curved_interface(4, comm), surface_fine = curved_interface(8, comm);
  check(surface_coarse[0] / surface_fine[0] > 2.5 && surface_coarse[1] / surface_fine[1] > 1.5,
        "curved dielectric surface field convergence", comm);
  if (rank == 0)
    std::cout << "PASS curved_interface phi_errors=" << surface_coarse[0] << ',' << surface_fine[0]
              << " surface_E_errors=" << surface_coarse[1] << ',' << surface_fine[1] << '\n';
  tracing(comm);
  if (rank == 0)
    std::cout << "PASS particle_tracing\n";
  particle_columns(comm);
  kernel_agreement(comm);
  charge_ledger_rounding(comm);
  coupled_pic(comm, directory);
  logged_sums(comm);
  if (rank == 0)
    std::cout << "PASS coupled_pic_and_output\n";
  load_balancing(comm, directory);
  plasma_oscillation(comm, directory);
  if (rank == 0)
    std::cout << "ALL VERIFICATIONS PASSED\n";
}
} // namespace ps
