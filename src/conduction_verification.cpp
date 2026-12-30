#include "talus/floating_verification.hpp"
#include "talus/output.hpp"
#include "talus/state_io.hpp"
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace ps {
namespace {
constexpr double solid_height = .35; // of the interface of make_slab
void check(bool ok, const std::string &message, MPI_Comm comm) {
  int local = ok ? 1 : 0, all;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all != 0, "Conduction verification failed: " + message);
}
bool close(double value, double expected, double tolerance) {
  return is_finite(value) && std::abs(value - expected) <= tolerance * std::max(1., std::abs(expected));
}
template <class Edit> Mesh make_mesh(RawMesh (*make)(int), int n, Edit edit, MeshOptions options, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (rank == 0) {
    raw = make(n);
    edit(raw);
  }
  return distribute(std::move(raw), comm, options);
}
RawMesh slab(int n) { return make_slab(n); }
RawMesh plasma_box(int n) { return make_slab(n, 0, 1, false); }
RawMesh shell(int n) { return floating_shell_mesh(n, {{1., 2.}}, n, {{12, 11}}); }
double height(const RawMesh &raw, const RawCell &c) {
  double z = 0;
  for (auto v : c.v) z += raw.points[v][2] / 4;
  return z;
}
FieldOptions leaky(double volume, double sheet, double step) {
  FieldOptions options;
  options.conductivity = {volume};
  options.surface_conductivity = {sheet};
  options.conduction_step = step;
  return options;
}
// Charge density sigma(x) on the interface, at the nodes of each face.
template <class Sigma> void charge_interface(ParticleSet &p, Sigma sigma) {
  for (std::size_t ci = 0; ci < p.mesh.cells.size(); ++ci) {
    const auto &c = p.mesh.cells[ci];
    for (int face = 0; face < 4; ++face)
      if (c.material == 1 && c.boundary[face] == 30)
        for (int i = 0; i < 4; ++i)
          if (i != face) p.surface[ci][face][i] = sigma(c.x[i]) * c.area(face) / 3;
  }
}
void step(ParticleSet &p, Field &f) {
  p.deposit(f);
  f.solve();
  p.conduct(f);
}
// Integral of the surface charge density of the output, times weight(x) at the nodes. At an edge the
// output spreads the charge over the walls too.
template <class Weight> double interface_charge(const Field &f, const ParticleSet &p, Weight weight) {
  const auto values = surface_fields(f, p, false);
  double sum = 0;
  for (const auto &c : f.mesh.cells)
    for (int face = 0; face < 4; ++face)
      if (c.material == 1 && observable_face(c, face))
        for (int i = 0; i < 4; ++i)
          if (i != face) sum += c.area(face) / 3 * values.sigma[c.node[i]] * weight(c.x[i]);
  return global_sum(sum, f.mesh.comm);
}
double unity(const V3 &) { return 1; }

// A charged sheet on a leaky layer over a grounded plate: everything depends on z only, so the
// discrete solution is the backward Euler decay of dQ/dt = -conductivity * V / h.
void leaking_layer(MPI_Comm comm) {
  const double eps = 4, conductivity = .8, dt = 2, sigma = .7, h = solid_height;
  const auto m = make_mesh(slab, 6, [](RawMesh &) {}, {}, comm);
  Field f(m, eps, {}, leaky(conductivity, 0, dt));
  ParticleSet p(m);
  charge_interface(p, [&](const V3 &) { return sigma; });
  const double capacity = eps / h + 1 / (1 - h);
  double charge = sigma, error = 0;
  for (int n = 1; n <= 12; ++n) {
    step(p, f);
    charge /= 1 + dt * conductivity / h / capacity;
    error = finite_max(error, std::abs(p.surface_charge() - charge));
    error = finite_max(error, std::abs(global_sum(p.electrode_charge, comm) - (sigma - charge)));
    error = finite_max(error, std::abs(f.load_sum() - charge));
    error = finite_max(error, std::abs(interface_charge(f, p, unity) - charge));
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const double z = m.nodes[i].x[2], shape = z <= h ? z / h : (1 - z) / (1 - h);
      error = finite_max(error, std::abs(f.potential[i] - charge / capacity * shape));
    }
  }
  check(charge < .3 * sigma, "the sheet has decayed", comm);
  check(global_max(error, comm) < 1e-9, "decay of a charged sheet into the electrode: " + std::to_string(error), comm);
  // Far beyond the relaxation time the layer carries the potential of the electrode, as a conductor.
  Field conductor(m, eps, [](const Node &node) { return node.boundary == 11 ? 1. : 0.; }, leaky(1, 0, 1e9));
  ParticleSet q(m);
  charge_interface(q, [&](const V3 &) { return sigma; });
  step(q, conductor);
  double field = 0;
  for (std::size_t i = 0; i < m.cells.size(); ++i)
    field = finite_max(field, norm(conductor.electric[i] - V3{0, 0, m.cells[i].material == 1 ? -1 / (1 - h) : 0}));
  check(global_max(field, comm) < 1e-7 && close(q.surface_charge(), -1 / (1 - h), 1e-7),
        "limit of a perfect conductor", comm);
  error = global_max(error, comm);
  if (m.rank == 0) std::cout << "PASS leaking_layer error=" << error << '\n';
}

// A leaky body that touches no metal, far beyond its relaxation time, is a floating conductor with the charge
// that lies on it: the solver has to find its potential, although a change of it costs next to no energy.
void isolated_body(MPI_Comm comm) {
  const auto m = make_mesh(plasma_box, 12, [](RawMesh &raw) {
    for (auto &c : raw.cells) {
      V3 x{};
      for (auto v : c.v) x = x + .25 * raw.points[v];
      if (std::max({std::abs(x[0] - .5), std::abs(x[1] - .5), std::abs(x[2] - .5)}) < .25) c.material = 2;
    }
  }, {}, comm);
  double error = 0, last = 0;
  for (const double duration : {1e6, 1e10}) {
    Field f(m, 4, [](const Node &node) { return node.boundary == 11 ? 1. : 0.; }, leaky(1, 0, duration));
    ParticleSet p(m);
    charge_interface(p, [](const V3 &x) { return .3 + x[2]; });
    const double charge = p.surface_charge();
    step(p, f);
    double low = 1e300, high = -1e300;
    for (const auto &c : m.cells)
      if (c.material == 2)
        for (int node : c.node) {
          low = std::min(low, f.potential[node]);
          high = std::max(high, f.potential[node]);
        }
    low = -global_max(-low, comm);
    high = global_max(high, comm);
    check(high - low < 10 / duration + 1e-9, "a good conductor has one potential", comm);
    check(std::abs(interface_charge(f, p, unity) - charge) < 1e-14 * duration, "Gauss' law on a good conductor", comm);
    error = finite_max(error, std::abs(p.surface_charge() - charge));
    if (duration > 1e6) check(high > .5 && close(high, last, 1e-5), "potential of an isolated conductor", comm);
    last = high;
  }
  check(global_max(error, comm) < 1e-12, "charge of an isolated conductor", comm);
  error = global_max(error, comm);
  if (m.rank == 0) std::cout << "PASS isolated_body potential=" << last << " error=" << error << '\n';
}

// Two leaky layers between electrodes. Charge gathers on their contact, which is no surface,
// until the current is the same on both sides.
void contact_charge(MPI_Comm comm) {
  const double dt = .2;
  const std::array<double, 2> eps{2, 5}, conductivity{.5, .1}; // above and below z = 1/2
  const auto m = make_mesh(plasma_box, 4, [](RawMesh &raw) {
    for (auto &c : raw.cells) c.material = height(raw, c) > .5 ? 2 : 3;
  }, {}, comm);
  FieldOptions options;
  options.material_epsilon = {eps[1]};
  options.conductivity = {conductivity[0], conductivity[1]};
  options.conduction_step = dt;
  Field f(m, eps[0], [](const Node &node) { return node.boundary == 11 ? 1. : 0.; }, options);
  ParticleSet p(m);
  double charge = 0, error = 0;
  for (int n = 1; n <= 10; ++n) {
    step(p, f);
    // charge = 2 eps0 (V - 1) + 2 eps1 V and its rate -2 s0 (V - 1) - 2 s1 V, at the end of the step.
    const double contact = (charge + 2 * eps[0] + dt * 2 * conductivity[0]) /
                           (2 * (eps[0] + eps[1]) + dt * 2 * (conductivity[0] + conductivity[1]));
    charge = 2 * eps[0] * (contact - 1) + 2 * eps[1] * contact;
    error = finite_max(error, std::abs(p.surface_charge() - charge));
    for (std::size_t i = 0; i < m.nodes.size(); ++i)
      if (std::abs(m.nodes[i].x[2] - .5) < 1e-12) error = finite_max(error, std::abs(f.potential[i] - contact));
  }
  check(charge > .1 && global_max(error, comm) < 1e-9, "charge on the contact of two leaky dielectrics", comm);
  error = global_max(error, comm);
  if (m.rank == 0) std::cout << "PASS contact_charge error=" << error << '\n';
}

// A wave of charge on a surface with a sheet conductivity spreads at the rate
// k sheet / (eps coth(k h) + coth(k (1 - h))).
double spreading_wave(int n, MPI_Comm comm) {
  const double eps = 4, sheet = .6, dt = .1, k = 2 * pi, h = solid_height;
  const auto m = make_mesh(slab, n, [](RawMesh &) {}, {{1, 1, 0}, {}, {}}, comm);
  Field f(m, eps, {}, leaky(0, sheet, dt));
  ParticleSet p(m);
  const auto wave = [&](const V3 &x) { return std::cos(k * x[0]); };
  charge_interface(p, [&](const V3 &x) { return .2 + wave(x); });
  const double start = interface_charge(f, p, wave), total = p.surface_charge();
  const int steps = 10;
  for (int i = 0; i < steps; ++i) step(p, f);
  const double rate = k * sheet / (eps / std::tanh(k * h) + 1 / std::tanh(k * (1 - h)));
  const double measured = std::pow(start / interface_charge(f, p, wave), 1. / steps) - 1;
  check(close(p.surface_charge(), total, 1e-12) && std::abs(global_sum(p.electrode_charge, comm)) < 1e-12,
        "a sheet current keeps the charge of the surface", comm);
  const double error = std::abs(measured / (rate * dt) - 1);
  if (m.rank == 0) std::cout << "spreading_wave n=" << n << " rate_error=" << error << '\n';
  return error;
}

// A floating body under a leaky coat. All of its field lines pass the coat, so that its charge
// decays by the relaxation time of the coat on any mesh, and moves to the outer surface.
Mesh coated_body(int n, MPI_Comm comm, bool free_space = false, bool half = false) {
  return make_mesh(shell, n, [&](RawMesh &raw) {
    if (free_space) mark_free_space_boundary(raw);
    for (auto &c : raw.cells) {
      V3 x{};
      for (auto v : c.v) x = x + .25 * raw.points[v];
      if (norm(x) < 1.45 && (!half || x[2] < 0)) c.material = 2;
    }
  }, {{}, {12}, {}}, comm);
}
void leaking_body(MPI_Comm comm, bool free_space, double conductivity = .4) {
  const double eps = 3, dt = .5;
  const auto m = coated_body(4, comm, free_space);
  auto options = leaky(conductivity, .1, dt);
  options.free_space = free_space;
  options.floating = {{12, 2.}};
  Field f(m, eps, {}, options);
  ParticleSet p(m);
  Physics model;
  model.species = {Species{}};
  model.species[0].name = "electron";
  model.species[0].ppc = 0;
  model.floating = options.floating;
  p.configure(model);
  double charge = 2, error = 0;
  PetscInt iterations = 0;
  for (int n = 1; n <= 8; ++n) {
    step(p, f);
    iterations = std::max(iterations, f.iterations);
    charge /= 1 + dt * conductivity / eps;
    error = finite_max(error, std::abs(p.body_charges().at(12) - charge));
    error = finite_max(error, std::abs(f.floating_charge.at(12) - charge));
    error = finite_max(error, std::abs(interface_charge(f, p, unity) - (2 - charge)));
    error = finite_max(error, std::abs(p.surface_charge() - 2));
    const auto values = surface_fields(f, p, false); // Gauss' law on the body
    double flux = 0;
    for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
      for (int face = 0; face < 4; ++face)
        if (m.cells[ci].boundary[face] == 12)
          flux += m.cells[ci].area(face) * face_sigma(m, values, static_cast<int>(ci), face);
    error = finite_max(error, std::abs(global_sum(flux, comm) - charge));
  }
  check(charge < 1.3 && global_max(error, comm) < 1e-8, "leakage of a floating body", comm);
  check(!free_space || iterations < 30, "iterations for a good conductor in free space", comm);
  error = global_max(error, comm);
  if (m.rank == 0) std::cout << "PASS leaking_body free_space=" << free_space << " conductivity=" << conductivity
                              << " error=" << error << " iterations=" << iterations << '\n';
}

// A steady current onto a dielectric whose surface meets metal: a body with a coat on one half, or the
// electrodes at both ends of a column. The field in the dielectric becomes steady, so that the metal in
// the end takes the share of the current that it would take if the dielectric were a conductor too,
// and the charge at the nodes that both share stops growing.
void contact_line(MPI_Comm comm, bool body) {
  const double current = .3, dt = .5;
  const auto m = body ? coated_body(4, comm, false, true) : make_mesh(plasma_box, 4, [](RawMesh &raw) {
    for (auto &c : raw.cells) {
      double x = 0;
      for (auto v : c.v) x += raw.points[v][0] / 4;
      if (x < .5) c.material = 2;
    }
  }, {}, comm);
  auto options = leaky(.4, .1, dt);
  if (body) options.floating = {{12, 0.}};
  Physics model;
  model.species = {Species{}};
  model.species[0].name = "electron";
  model.species[0].ppc = 0;
  model.floating = options.floating;
  const auto metal = [&](const ParticleSet &p) {
    return body ? p.body_charges().at(12) : global_sum(p.electrode_charge, comm);
  };
  const auto shared = [&](const ParticleSet &p) { // charge of particles at the nodes on the metal
    double sum = 0;
    for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
      for (int i = 0; i < 4; ++i) {
        const auto &x = m.cells[ci].x[i];
        if (body ? norm(x) < 1 + 1e-9 : std::min(x[2], 1 - x[2]) < 1e-9)
          for (int face = 0; face < 4; ++face) sum += p.surface[ci][face][i];
      }
    return global_sum(sum, comm);
  };
  options.conductivity = {1e8};
  Field conductor(m, 3, {}, options);
  ParticleSet source(m);
  source.configure(model);
  charge_interface(source, [&](const V3 &) { return current * dt; });
  const auto deposit = source.surface;
  const double added = source.surface_charge(), added_shared = shared(source);
  step(source, conductor);
  const double share = metal(source) / added;
  check(added_shared > .01 * added && std::abs(shared(source)) < 1e-6 * added && share > .1,
        "a good conductor keeps no charge at its contact", comm);
  options.conductivity = {.4};
  Field f(m, 3, {}, options);
  ParticleSet p(m);
  p.configure(model);
  double error = 0, charge = 0, held = 0, rate = 0, growth = 0;
  for (int n = 1; n <= 200; ++n) {
    for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
      for (int face = 0; face < 4; ++face)
        for (int i = 0; i < 4; ++i) p.surface[ci][face][i] += deposit[ci][face][i];
    step(p, f);
    rate = metal(p) - charge;
    charge += rate;
    growth = shared(p) - held;
    held += growth;
    error = finite_max(error, std::abs((p.surface_charge() + (body ? 0 : charge)) / (n * added) - 1));
    error = finite_max(error, std::abs(f.load_sum() - p.surface_charge()) / (n * added));
  }
  check(global_max(error, comm) < 1e-11, "charge balance with a contact line", comm);
  check(held > 0 && std::abs(growth) < 1e-6 * added, "steady charge on a contact line", comm);
  check(close(rate / added, share, 1e-5), "steady current through a contact line", comm);
  error = global_max(error, comm);
  if (m.rank == 0)
    std::cout << "PASS contact_line body=" << body << " share=" << share << " rate=" << rate / added - share
              << " growth=" << growth / added << " balance=" << error << '\n';
}

// Particles, a body with a coat on one half and leakage together: the charge balance of every step,
// and the same run continued from a checkpoint.
void checkpoint(MPI_Comm comm, const std::string &directory) {
  const auto m = coated_body(4, comm, false, true);
  RunState state;
  state.dt = .02;
  state.epsilon = 3;
  state.field = leaky(2, .5, 0);
  state.field.floating = {{12, .5}};
  Physics model;
  Species electron;
  electron.name = "electron";
  electron.ppc = 4;
  Species ion = electron;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = 25;
  model.species = {electron, ion};
  model.floating = state.field.floating;
  model.surface_charging_factor = 2;
  const auto options = [&](const RunState &run) {
    auto o = run.field;
    o.conduction_step = run.dt * run.physics.surface_charging_factor;
    return o;
  };
  state.physics = model;
  Field f(m, state.epsilon, {}, options(state));
  ParticleSet p(m);
  p.initialize(model);
  state.physics = p.physics;
  p.deposit(f);
  f.solve();
  const double initial = p.plasma_charge() + p.surface_charge();
  state.initial_charge = initial;
  double defect = 0;
  const auto advance = [&](ParticleSet &particles, Field &field, int first, int last) {
    for (int n = first; n <= last; ++n) {
      particles.advance(field, state.dt, n);
      step(particles, field);
      particles.finish_step(field);
      const double surface = particles.surface_charge(), plasma = particles.plasma_charge();
      defect = finite_max(defect, std::abs(field.load_sum() - plasma - surface));
      defect = finite_max(defect, std::abs(plasma + surface + global_sum(particles.electrode_charge, comm) -
                                           global_sum(particles.external_charge, comm) - initial));
    }
  };
  advance(p, f, 1, 40);
  const auto path = directory + "/conduction.h5";
  std::error_code ignored;
  if (m.rank == 0) std::filesystem::remove(path, ignored);
  state.step = 40;
  write_state(m, f, p, state, path);
  const auto restored = read_run_state(path, comm);
  check(restored.field.conductivity == f.options.conductivity &&
            restored.field.surface_conductivity == f.options.surface_conductivity,
        "conductivities survive a checkpoint", comm);
  const auto copy = read_mesh_state(path, comm);
  Field g(copy, restored.epsilon, {}, options(restored));
  ParticleSet q(copy);
  q.configure(restored.physics);
  restore_state(path, q, g);
  check(q.surface_charge() == p.surface_charge() || m.size > 1, "charge of the dielectrics after a restart", comm);
  q.deposit(g); // as at the start of a run, whose first record comes before a solve
  check(std::abs(g.load_sum() - q.plasma_charge() - q.surface_charge()) < 1e-11, "charge of the nodes after a restart", comm);
  advance(p, f, 41, 120);
  advance(q, g, 41, 120);
  double difference = std::abs(p.body_charges().at(12) - q.body_charges().at(12));
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    difference = finite_max(difference, std::abs(f.potential[i] - g.potential[i]));
  const auto conducted = f.local_values(f.conducted), continued = g.local_values(g.conducted);
  double moved = 0;
  for (std::size_t i = 0; i < conducted.size(); ++i) {
    difference = finite_max(difference, std::abs(conducted[i] - continued[i]));
    moved = finite_max(moved, std::abs(conducted[i]));
  }
  difference = global_max(difference, comm);
  check(global_max(moved, comm) > 1e-3 && global_sum(double(p.dielectric_hits), comm) > 0,
        "the run has hits on the coat and leakage", comm);
  check(defect < 1e-11, "charge balance of every step", comm);
  check(m.size == 1 ? difference == 0 : difference < 1e-9, "a restart continues the run", comm);
  if (m.rank == 0)
    std::cout << "PASS conduction_checkpoint defect=" << defect << " restart_difference=" << difference << '\n';
}
void input_checks(MPI_Comm comm) {
  const auto m = make_mesh(slab, 2, [](RawMesh &) {}, {}, comm);
  const auto refused = [&](const FieldOptions &options) {
    try {
      Field f(m, 4, {}, options);
    } catch (const std::exception &) {
      return true;
    }
    return false;
  };
  auto two = leaky(1, 0, 1);
  two.conductivity = {1, 1};
  check(refused(two) && refused(leaky(-1, 0, 1)) && refused(leaky(0, -1, 1)) && refused(leaky(1, 0, 0)) &&
            !refused(leaky(1, 1, 1)),
        "refusal of invalid conductivities", comm);
}
} // namespace

void verify_conduction(MPI_Comm comm, const std::string &directory) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  if (rank == 0) std::filesystem::create_directories(directory);
  MPI_Barrier(comm);
  std::cout << std::setprecision(6);
  input_checks(comm);
  leaking_layer(comm);
  isolated_body(comm);
  contact_charge(comm);
  const double coarse = spreading_wave(8, comm), fine = spreading_wave(16, comm);
  check(fine < .025 && coarse / fine > 3.3, "second-order spreading of a surface charge", comm);
  leaking_body(comm, false);
  leaking_body(comm, true);
  leaking_body(comm, true, 1e4);
  // GMRES named by the user keeps the settings that a good conductor needs.
  PS_PETSC(PetscOptionsSetValue(nullptr, "-exterior_ksp_type", "gmres"));
  leaking_body(comm, true, 1e4);
  PS_PETSC(PetscOptionsClearValue(nullptr, "-exterior_ksp_type"));
  contact_line(comm, true);
  contact_line(comm, false);
  checkpoint(comm, directory);
  if (rank == 0) std::cout << "CONDUCTION VERIFICATIONS PASSED\n";
}
} // namespace ps
