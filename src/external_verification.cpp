#include "talus/floating_verification.hpp"
#include "talus/output.hpp"
#include "talus/particles.hpp"
#include "talus/surface.hpp"
#include <iostream>

// Electric fields with sources outside of the simulation: Field::set_external_field and set_external_potential.
namespace ps {
namespace {
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int local = ok ? 1 : 0, all;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all != 0, "External field verification failed: " + message);
}
void report(const Mesh &m, const std::string &name, double error, double tolerance) {
  error = global_max(error, m.comm);
  check(is_finite(error) && error < tolerance, name + ": " + std::to_string(error), m.comm);
  if (m.rank == 0) std::cout << "PASS " << name << " error=" << error << '\n';
}
template <class Make> Mesh make_mesh(Make make, MeshOptions options, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return distribute(rank == 0 ? make() : RawMesh{}, comm, options);
}
template <class Value> void set_potential(Field &f, Value value) {
  std::vector<double> owned;
  for (const auto &node : f.mesh.field_nodes) owned.push_back(value(node.x));
  f.set_external_potential(owned);
}
// Some charge on every surface of a dielectric.
void charge_surfaces(ParticleSet &p) {
  for (std::size_t ci = 0; ci < p.mesh.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      for (int i = 0; i < 4; ++i)
        if (const auto &c = p.mesh.cells[ci]; c.material == 1 && c.boundary[face] == 30 && i != face)
          p.surface[ci][face][i] = (.4 + c.x[i][0] - .7 * c.x[i][1]) * c.area(face) / 3;
}
void step(ParticleSet &p, Field &f) {
  p.deposit(f);
  f.solve();
  p.conduct(f);
}
double difference(const std::vector<double> &a, const std::vector<double> &b) {
  double error = a.size() == b.size() ? 0 : 1e300;
  for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) error = finite_max(error, std::abs(a[i] - b[i]));
  return error;
}
// The fields, and what the output derives from them.
double difference(const Field &f, const ParticleSet &p, const Field &g, const ParticleSet &q) {
  double error = 0;
  for (std::size_t i = 0; i < f.electric.size(); ++i) error = finite_max(error, norm(f.electric[i] - g.electric[i]));
  const auto a = surface_fields(f, p, false), b = surface_fields(g, q, false);
  for (const auto values : {&SurfaceFields::flux, &SurfaceFields::sigma, &SurfaceFields::body_sigma})
    error = finite_max(error, difference(a.*values, b.*values));
  return finite_max(error, std::abs(p.surface_charge() - q.surface_charge()));
}
FieldOptions leaky(double conductivity) {
  FieldOptions options;
  options.conductivity = {conductivity};
  options.surface_conductivity = {.3 * conductivity};
  options.conduction_step = .5;
  return options;
}
const V3 uniform{.3, -.2, .5};
double linear(const V3 &x) { return -dot(uniform, x); }

// Without anything that responds, an external potential of any shape adds to the one of the plasma and the electrodes.
void vacuum(MPI_Comm comm) {
  const auto m = make_mesh([] { return make_slab(6, .1, 1, false); }, {}, comm);
  const auto bc = [](const Node &node) { return node.boundary == 11 ? 1. : 0.; };
  const auto wave = [](const V3 &x) { return std::sin(3 * x[0] + x[2]) + x[1] * x[1]; };
  Field f(m, 1, bc), g(m, 1, bc);
  ParticleSet p(m);
  for (auto *field : {&f, &g}) // it stays with this rank until the solve, also while the external potential changes
    for (const auto &c : m.cells) {
      std::array<double, 4> charge;
      charge.fill(c.volume * c.center()[1]);
      field->add(c, charge);
    }
  f.solve();
  for (const double amplitude : {3., 1.}) { // the last one holds
    set_potential(g, [&](const V3 &x) { return amplitude * wave(x); });
    g.solve();
  }
  double error = std::abs(f.load_sum() - g.load_sum());
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    error = finite_max(error, std::abs(g.potential[i] - f.potential[i] - wave(m.nodes[i].x)));
  report(m, "external_superposition", error, 1e-9);
  // The field of a potential without charges in the mesh, at the nodes of the electrodes that belong to no side.
  const auto distant = [](const V3 &x) { return std::sin(3 * x[0] + .2) * std::exp(3 * x[2] - 3); };
  set_potential(g, distant);
  g.solve();
  const auto of_plasma = surface_fields(f, p, false), of_both = surface_fields(g, p, false);
  error = 0;
  double strongest = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto &x = m.nodes[i].x;
    if (std::abs(x[2] * (1 - x[2])) > 1e-9 || of_plasma.area[i] == 0) continue;
    if (std::min({x[0], x[1], 1 - x[0], 1 - x[1]}) < 1e-9) continue;
    const double exact = (x[2] < .5 ? -3 : 3) * distant(x);
    error = finite_max(error, std::abs(of_both.flux[i] - of_plasma.flux[i] - exact));
    strongest = std::max(strongest, std::abs(exact));
  }
  check(global_max(strongest, comm) > 2.5, "nodes of the electrodes", comm);
  report(m, "external_field_at_a_surface", error, .1);
}
// The sources of a linear potential are the electrodes, where no field line meets a wall: a solution with that
// potential on them and one that takes it from outside are the same, with dielectrics, leakage and a floating body.
void electrodes(MPI_Comm comm) {
  double error = 0;
  for (const bool body : {false, true}) {
    const auto m = make_mesh([&] {
      if (!body) return make_slab(6);
      auto raw = floating_shell_mesh(4, {{1., 2.}}, 4, {{12, 11}});
      for (auto &c : raw.cells) {
        V3 x{};
        for (auto v : c.v) x = x + .25 * raw.points[v];
        if (norm(x) < 1.45 && x[2] < 0) c.material = 2;
      }
      return raw;
    }, {{}, body ? std::vector<int>{12} : std::vector<int>{}}, comm);
    auto options = leaky(.4);
    Physics model;
    model.species = {Species{}};
    model.species[0].name = "electron";
    model.species[0].ppc = 0;
    if (body) model.floating = options.floating = {{12, 1.5}};
    const auto given = [&](const V3 &x) { return body ? linear(x) : -uniform[2] * x[2]; };
    Field f(m, 3, [&](const Node &node) { return .2 + given(node.x); }, options);
    Field g(m, 3, [](const Node &) { return .2; }, options);
    ParticleSet p(m), q(m);
    set_potential(g, given);
    for (auto *particles : {&p, &q}) {
      particles->configure(model);
      charge_surfaces(*particles);
    }
    for (int n = 0; n < 4; ++n) {
      step(p, f);
      step(q, g);
      error = finite_max(error, finite_max(difference(f, p, g, q), difference(f.potential, g.potential)));
      if (body) error = finite_max(error, std::abs(f.floating_potential.at(12) - g.floating_potential.at(12)));
    }
    if (body) report(m, "external_or_electrodes", error, 1e-8);
  }
}
// A body that fills a part of the bottom up to three walls has its own charge and that which ends the field lines of the
// external field on it, but no part of the field through the walls.
void body_at_walls(MPI_Comm comm) {
  const auto m = make_mesh([] {
    auto raw = make_slab(4, 0, 1, false);
    for (auto &face : raw.faces)
      if (face.second == 10) {
        double x = 0;
        for (auto v : face.first) x += raw.points[v][0] / 3;
        face.second = x > .5 ? 12 : 20;
      }
    return raw;
  }, {{}, {12}}, comm);
  FieldOptions options;
  options.floating = {{12, .8}};
  Physics model;
  model.species = {Species{}};
  model.species[0].name = "electron";
  model.species[0].ppc = 0;
  model.floating = options.floating;
  Field f(m, 1, {}, options);
  ParticleSet p(m);
  p.configure(model);
  set_potential(f, linear);
  step(p, f);
  const auto values = surface_fields(f, p, false);
  double charge = 0;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (m.cells[ci].boundary[face] == 12)
        charge += m.cells[ci].area(face) * face_sigma(m, values, static_cast<int>(ci), face);
  report(m, "external_body_at_walls", std::abs(global_sum(charge, comm) - .8 - .5 * uniform[2]), 1e-9);
}
// The same uniform field, once as such and once as a potential.
void uniform_or_potential(MPI_Comm comm) {
  double error = 0;
  for (const bool open : {false, true}) {
    const auto m = make_mesh([&] {
      auto raw = make_slab(4, 0, 1, !open);
      if (open) {
        mark_free_space_boundary(raw);
        for (auto &c : raw.cells) {
          V3 x{};
          for (auto v : c.v) x = x + .25 * raw.points[v];
          c.material = std::max({std::abs(x[0] - .5), std::abs(x[1] - .5), std::abs(x[2] - .5)}) < .25 ? 2 : 1;
        }
      }
      return raw;
    }, {}, comm);
    auto options = leaky(.4);
    options.free_space = open;
    Field f(m, 3, {}, options), g(m, 3, {}, options);
    ParticleSet p(m), q(m);
    for (auto *particles : {&p, &q}) charge_surfaces(*particles);
    f.set_external_field(uniform);
    set_potential(g, linear);
    for (int n = 0; n < 3; ++n) {
      step(p, f);
      step(q, g);
      error = finite_max(error, difference(f, p, g, q));
      error = finite_max(error, std::abs(f.energy() - g.energy()));
      for (std::size_t i = 0; i < m.nodes.size(); ++i)
        error = finite_max(error, std::abs(f.potential[i] + linear(m.nodes[i].x) - g.potential[i]));
    }
    if (!open) continue;
    report(m, "external_field_or_potential", error, 1e-7);
    // Nothing responds to a constant potential, which is then all of the right-hand side.
    Field constant(m, 3, {}, options);
    set_potential(constant, [](const V3 &) { return 5.; });
    constant.solve();
    error = constant.relative_residual;
    for (const double value : constant.potential) error = finite_max(error, std::abs(value - 5));
    report(m, "constant_external_potential", error, 1e-7);
  }
}
// Over a flat dielectric, a field along the surface stays as it is; across it, D is continuous.
void layer(MPI_Comm comm) {
  const double eps = 4, h = .35; // the interface of make_slab
  const auto m = make_mesh([] { return make_slab(6); }, {{1, 1, 0}, {}, {}}, comm);
  Field f(m, eps), leaking(m, eps, {}, leaky(.4));
  ParticleSet p(m), q(m);
  f.set_external_field(uniform);
  leaking.set_external_field({uniform[0], uniform[1], 0});
  step(p, f);
  for (int n = 0; n < 3; ++n) step(q, leaking);
  const double d = uniform[2] / (h / eps + 1 - h);
  double error = std::abs(q.surface_charge());
  for (std::size_t i = 0; i < m.cells.size(); ++i) {
    error = finite_max(error, norm(f.electric[i] - V3{uniform[0], uniform[1], m.cells[i].material == 1 ? d : d / eps}));
    error = finite_max(error, norm(leaking.electric[i] - V3{uniform[0], uniform[1], 0}));
  }
  report(m, "external_field_on_a_layer", error, 1e-9);
  // The model of the outer sheath takes the field at its plane for that of the plasma.
  FieldOptions options;
  options.reservoir_potential = {{11, 0.}};
  options.plane_tag = 11;
  Field sheath(m, eps, {}, options);
  bool refused = false;
  try {
    sheath.set_external_field(uniform);
  } catch (const std::exception &) {
    refused = true;
  }
  check(refused, "an external electric field at the outer sheath", comm);
}
// A charged conducting sphere of radius 1 in free space, in a uniform field: V = Q / (4 pi), and a dipole outside.
double sphere(int n, bool matrix_free, MPI_Comm comm) {
  const auto m = make_mesh([&] {
    auto raw = floating_shell_mesh(n, {{1., 2.}}, n, {{12, 11}});
    mark_free_space_boundary(raw);
    return raw;
  }, {{}, {12}}, comm);
  FieldOptions options;
  options.free_space = true;
  options.bem_matrix_free = matrix_free;
  const double charge = 2, strength = .6;
  double worst = 0;
  for (const bool charged : {false, true}) {
    options.floating = {{12, charged ? charge : 0.}};
    Field f(m, 1, {}, options);
    set_potential(f, [&](const V3 &x) { return .3 - strength * x[2]; });
    f.solve();
    double error = std::abs(f.floating_potential.at(12) - (charged ? charge / (4 * pi) : 0) - .3);
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const auto &x = m.nodes[i].x;
      const double r = norm(x), exact = .3 + (charged ? charge / (4 * pi * r) : 0) - strength * x[2] * (1 - 1 / (r * r * r));
      error = finite_max(error, std::abs(f.potential[i] - exact));
    }
    if (!charged) { // the energy outside is that of the dipole
      const double exact = pi / 6 * strength * strength;
      error = finite_max(error, std::abs(f.exterior_energy() - exact) / 3);
    }
    worst = finite_max(worst, error);
  }
  worst = global_max(worst, comm);
  if (m.rank == 0)
    std::cout << "external_field_on_a_sphere n=" << n << " matrix_free=" << matrix_free << " error=" << worst << '\n';
  return worst;
}
} // namespace

void verify_external(MPI_Comm comm) {
  vacuum(comm);
  electrodes(comm);
  body_at_walls(comm);
  uniform_or_potential(comm);
  layer(comm);
  const double coarse = sphere(3, false, comm), fine = sphere(6, false, comm);
  check(fine < .02 && fine < .4 * coarse, "a sphere in a uniform field", comm);
  check(std::abs(sphere(3, true, comm) - coarse) < 1e-7, "the exterior solver without a matrix", comm);
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0) std::cout << "EXTERNAL FIELD VERIFICATIONS PASSED\n";
}
} // namespace ps
