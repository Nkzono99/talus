#include "plasmasim/balance.hpp"
#include "plasmasim/output.hpp"
#include <algorithm>
#include <iostream>

namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int local = ok, all = 0;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, "Boundary verification failed: " + message);
}
Mesh periodic_mesh(int n, MPI_Comm comm, std::array<int, 3> axes = {1, 1, 1}) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return distribute(rank == 0 ? make_slab(n, 0, 1, false) : RawMesh{}, comm, {axes});
}
std::array<double, 2> periodic_poisson(int n, MPI_Comm comm) {
  auto mesh = periodic_mesh(n, comm);
  check(mesh.global_nodes == n * n * n, "periodic geometric node equivalence", comm);
  Field field(mesh, 1);
  constexpr double a = .5854101966249685, b = .1381966011250105;
  const auto potential = [](const V3 &x) { return std::cos(2 * pi * x[0]); };
  for (const auto &c : mesh.cells) {
    std::array<double, 4> load{};
    for (int q = 0; q < 4; ++q) {
      V3 x{};
      for (int i = 0; i < 4; ++i)
        x = x + (i == q ? a : b) * c.x[i];
      for (int i = 0; i < 4; ++i)
        load[i] += .25 * c.volume * (i == q ? a : b) * 4 * pi * pi * potential(x);
    }
    field.add(c, load);
  }
  field.assemble_load();
  field.solve();
  double ep = 0, ee = 0;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    for (int q = 0; q < 4; ++q) {
      V3 x{};
      double p = 0;
      for (int i = 0; i < 4; ++i) {
        x = x + (i == q ? a : b) * c.x[i];
        p += (i == q ? a : b) * field.potential[c.node[i]];
      }
      const auto de = field.electric[ci] - V3{2 * pi * std::sin(2 * pi * x[0]), 0, 0};
      ep += .25 * c.volume * std::pow(p - potential(x), 2);
      ee += .25 * c.volume * dot(de, de);
    }
  }
  check(field.relative_residual < 1e-9, "periodic Poisson residual", comm);
  return {std::sqrt(global_sum(ep, comm)), std::sqrt(global_sum(ee, comm))};
}
void periodic_particles(MPI_Comm comm) {
  auto mesh = periodic_mesh(4, comm);
  Field f(mesh, 1, {}, {true});
  ParticleSet p(mesh);
  Physics physics;
  Species s;
  s.name = "test";
  s.density = 0;
  s.ppc = 0;
  s.macro_weight = 1;
  physics.species = {s};
  p.configure(physics);
  // Nonuniform population forces new partition cuts; several box traversals.
  const V3 v{2.19, -3.13, 1.31};
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto center = mesh.cells[ci].center();
    const int count = center[0] < .3 && center[1] < .3 && center[2] < .3 ? 13 : 1;
    for (int j = 0; j < count; ++j)
      p.particles.push_back(
          p.create_particle(static_cast<int>(ci), 0, mesh.cells[ci].center(), v, 1));
  }
  const auto initial_count = p.count();
  p.drift(.4);
  BalanceOptions balance;
  balance.threshold = 1;
  balance.min_improvement = 0;
  const auto redistributed = rebalance(mesh, p, f, balance, true);
  check(mesh.size == 1 || redistributed.changed, "periodic test actually changes cell ownership",
        comm);
  p.drift(.7);
  check(p.count() == initial_count, "periodic particle count", comm);
  double error = 0;
  // Regenerate the tiny reference geometry for stable cell IDs (verification only).
  const auto raw = make_slab(4, 0, 1, false);
  for (const auto &particle : p.particles) {
    const auto &birth = raw.cells.at(particle.id >> 32);
    V3 x{};
    for (auto vertex : birth.v)
      x = x + .25 * raw.points[vertex];
    x = x + 1.1 * v;
    for (double &coordinate : x)
      coordinate -= std::floor(coordinate);
    error = finite_max(error, norm(particle.x - x) + norm(particle.v - v));
  }
  check(global_max(error, comm) < 1e-10, "periodic wrap after migration and rebalance", comm);
  p.deposit(f);
  f.solve();
  check(std::abs(f.neutralizing_charge + f.load_sum()) < 1e-10, "explicit neutralizing background",
        comm);
  Field strict(mesh, 1);
  p.deposit(strict);
  bool rejected = false;
  try {
    strict.solve();
  } catch (const std::exception &) {
    rejected = true;
  }
  check(rejected, "non-neutral periodic Poisson rejection", comm);
  // A uniform source is exactly canceled by a uniform background, not a nodal constant.
  f.clear_load();
  for (const auto &c : mesh.cells) {
    std::array<double, 4> q;
    q.fill(c.volume / 4);
    f.add(c, q);
  }
  f.assemble_load();
  f.solve();
  error = 0;
  for (const auto &e : f.electric)
    error = finite_max(error, norm(e));
  check(global_max(error, comm) < 1e-9 && std::abs(f.neutralizing_charge + 1) < 1e-12,
        "uniform background uses consistent FEM volume load", comm);
}
void mixed_periodic(MPI_Comm comm) {
  auto mesh = periodic_mesh(4, comm, {1, 1, 0});
  Field f(mesh, 1, [](const Node &n) { return n.x[2]; });
  f.assemble_load();
  f.solve();
  double error = 0;
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    error = finite_max(error, std::abs(f.potential[i] - mesh.nodes[i].x[2]));
  for (const auto &e : f.electric)
    error = finite_max(error, norm(e - V3{0, 0, -1}));
  check(global_max(error, comm) < 1e-9, "mixed periodic/Dirichlet linear solution", comm);
}
std::array<double, 2> isolated_charge(int n, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw = rank == 0 ? make_slab(n, 0, 1, false) : RawMesh{};
  for (auto &face : raw.faces)
    face.second = 50;
  auto mesh = distribute(std::move(raw), comm);
  FieldOptions options;
  options.free_space = true;
  Field f(mesh, 1, {}, options);
  constexpr double radius = .35, a = .5854101966249685, b = .1381966011250105;
  const auto exact = [](const V3 &x) {
    const double r = norm(x - V3{.5, .5, .5}), s = r / radius;
    return s >= 1
               ? 8 * radius * radius * radius / (105 * r)
               : radius * radius * (1. / 6 - s * s / 6 + std::pow(s, 4) / 10 - std::pow(s, 6) / 42);
  };
  for (const auto &c : mesh.cells) {
    std::array<double, 4> load{};
    for (int q = 0; q < 4; ++q) {
      V3 x{};
      for (int i = 0; i < 4; ++i)
        x = x + (i == q ? a : b) * c.x[i];
      const double s = norm(x - V3{.5, .5, .5}) / radius;
      const double rho = s < 1 ? std::pow(1 - s * s, 2) : 0;
      for (int i = 0; i < 4; ++i)
        load[i] += .25 * c.volume * (i == q ? a : b) * rho;
    }
    f.add(c, load);
  }
  f.assemble_load();
  f.solve();
  double error = 0, scale = 0, boundary = 0;
  for (const auto &c : mesh.cells)
    for (int q = 0; q < 4; ++q) {
      V3 x{};
      double p = 0;
      for (int i = 0; i < 4; ++i) {
        x = x + (i == q ? a : b) * c.x[i];
        p += (i == q ? a : b) * f.potential[c.node[i]];
      }
      error += .25 * c.volume * std::pow(p - exact(x), 2);
      scale += .25 * c.volume * std::pow(exact(x), 2);
    }
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const auto &x = mesh.nodes[i].x;
    if (x[0] == 0 || x[0] == 1 || x[1] == 0 || x[1] == 1 || x[2] == 0 || x[2] == 1)
      boundary = finite_max(boundary, std::abs(f.potential[i] / exact(x) - 1));
  }
  check(f.relative_residual < 1e-8 && f.energy() > 0, "isolated charge residual and energy", comm);
  return {std::sqrt(global_sum(error, comm) / global_sum(scale, comm)), global_max(boundary, comm)};
}
std::array<double, 3> dielectric_sphere(const std::string &path, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw = rank == 0 ? read_gmsh(path) : RawMesh{};
  for (auto &face : raw.faces)
    if (face.second != 30)
      face.second = 50;
  auto mesh = distribute(std::move(raw), comm);
  FieldOptions options;
  options.free_space = true;
  constexpr double eps = 4, R = .2, a = .5854101966249685, b = .1381966011250105;
  Field f(mesh, eps, {}, options);
  for (const auto &c : mesh.cells)
    if (c.material == 2) {
      std::array<double, 4> q;
      q.fill(c.volume / 4);
      f.add(c, q);
    }
  f.assemble_load();
  f.solve();
  double error = 0, scale = 0, ee = 0, es = 0;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    for (int q = 0; q < 4; ++q) {
      V3 x{};
      double p = 0;
      for (int i = 0; i < 4; ++i) {
        x = x + (i == q ? a : b) * c.x[i];
        p += (i == q ? a : b) * f.potential[c.node[i]];
      }
      const auto rvec = x - V3{.5, .5, .5};
      const double r = norm(rvec);
      const double exact = r >= R ? R * R * R / (3 * r) : R * R / 3 + (R * R - r * r) / (6 * eps);
      error += .25 * c.volume * std::pow(p - exact, 2);
      scale += .25 * c.volume * exact * exact;
      if (r < .16 || r > .24) {
        const V3 exact_e = (r < R ? 1 / (3 * eps) : R * R * R / (3 * r * r * r)) * rvec;
        const auto de = f.electric[ci] - exact_e;
        ee += .25 * c.volume * dot(de, de);
        es += .25 * c.volume * dot(exact_e, exact_e);
      }
    }
  }
  check(f.relative_residual < 1e-8, "dielectric exterior residual", comm);
  return {std::sqrt(global_sum(error, comm) / global_sum(scale, comm)),
          std::sqrt(global_sum(ee, comm) / global_sum(es, comm)),
          std::abs(f.load_sum() / (4 * pi * R * R * R / 3) - 1)};
}
} // namespace
void verify_boundaries(MPI_Comm comm) {
  const auto coarse = periodic_poisson(4, comm), fine = periodic_poisson(8, comm);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0)
    std::cout << "periodic_errors phi=" << coarse[0] << ',' << fine[0] << " E=" << coarse[1] << ','
              << fine[1] << '\n';
  check(coarse[0] / fine[0] > 3.5 && coarse[1] / fine[1] > 1.8, "periodic P1 convergence", comm);
  periodic_particles(comm);
  mixed_periodic(comm);
  if (rank == 0)
    std::cout << "PASS periodic_field_particles_background_rebalance\n";
  const auto open_coarse = isolated_charge(4, comm), open_fine = isolated_charge(8, comm);
  if (rank == 0)
    std::cout << "free_space_errors relative_phi=" << open_coarse[0] << ',' << open_fine[0]
              << " boundary=" << open_coarse[1] << ',' << open_fine[1] << '\n';
  check(open_coarse[0] / open_fine[0] > 2.5 && open_fine[0] < .05 && open_fine[1] < .05,
        "free-space radial charge potential and convergence", comm);
  if (rank == 0)
    std::cout << "PASS unbounded_exterior_potential\n";
}
void verify_exterior_dielectric(MPI_Comm comm, const std::string &coarse, const std::string &fine) {
  const auto a = dielectric_sphere(coarse, comm), b = dielectric_sphere(fine, comm);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0)
    std::cout << "dielectric_exterior_errors phi=" << a[0] << ',' << b[0] << " E=" << a[1] << ','
              << b[1] << " geometry=" << a[2] << ',' << b[2] << '\n';
  check(a[0] / b[0] > 2 && b[0] < .04 && a[1] > b[1] && b[1] < .3,
        "isolated dielectric sphere analytic solution and refinement", comm);
  if (rank == 0)
    std::cout << "PASS unbounded_dielectric_polarization\n";
}
} // namespace ps
