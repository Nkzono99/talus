#include "talus/floating_verification.hpp"
#include "talus/state_io.hpp"
#include "talus/balance.hpp"
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <filesystem>

namespace ps {
RawMesh floating_shell_mesh(int n, const std::vector<std::array<double, 2>> &shells,
                            int radial, const std::vector<std::array<int, 2>> &tags) {
  require(n > 0 && radial > 0 && shells.size() == tags.size(), "Invalid spherical-shell test mesh");
  std::map<std::array<int, 3>, PetscInt> vertex;
  std::vector<V3> direction;
  const auto node = [&](std::array<int, 3> p) {
    auto entry = vertex.emplace(p, vertex.size());
    if (entry.second) {
      V3 x{2. * p[0] / n - 1, 2. * p[1] / n - 1, 2. * p[2] / n - 1};
      direction.push_back((1 / norm(x)) * x);
    }
    return entry.first->second;
  };
  std::vector<std::array<PetscInt, 3>> triangles;
  for (int axis = 0; axis < 3; ++axis)
    for (int side : {0, n})
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
          std::array<PetscInt, 4> v;
          for (int k = 0; k < 4; ++k) {
            std::array<int, 3> p{};
            p[axis] = side;
            p[(axis + 1) % 3] = i + (k == 1 || k == 2);
            p[(axis + 2) % 3] = j + (k >= 2);
            v[k] = node(p);
          }
          triangles.push_back({v[0], v[1], v[2]});
          triangles.push_back({v[0], v[2], v[3]});
        }
  for (auto &t : triangles) std::sort(t.begin(), t.end());
  RawMesh mesh;
  for (std::size_t s = 0; s < shells.size(); ++s) {
    const PetscInt base = mesh.points.size(), count = direction.size();
    for (int k = 0; k <= radial; ++k) {
      const double r = shells[s][0] + (shells[s][1] - shells[s][0]) * k / radial;
      for (const auto &x : direction) mesh.points.push_back(r * x);
    }
    for (const auto &t : triangles) {
      for (int k = 0; k < radial; ++k) {
        const auto a = base + k * count + t[0], b = base + k * count + t[1],
                   c = base + k * count + t[2];
        mesh.cells.push_back({{a, b, c, c + count}, 1});
        mesh.cells.push_back({{a, b, b + count, c + count}, 1});
        mesh.cells.push_back({{a, a + count, b + count, c + count}, 1});
      }
      for (int side = 0; side < 2; ++side) {
        auto f = t;
        for (auto &v : f) v += base + side * radial * count;
        mesh.faces[f] = tags[s][side];
      }
    }
  }
  return mesh;
}
namespace {
void check(bool ok, const char *message, MPI_Comm comm) {
  int local = ok, all;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, std::string("Floating verification: ") + message);
}
Physics model(const std::map<int, double> &bodies) {
  Physics p;
  Species e; e.name = "electron"; e.ppc = 0; e.macro_weight = .001;
  p.species = {e}; p.floating = bodies;
  return p;
}
double surface_charge(const Field &f, const ParticleSet &p, int tag) {
  const auto v = surface_fields(f, p, false);
  double q = 0;
  for (std::size_t ci = 0; ci < f.mesh.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face)
      if (f.mesh.cells[ci].boundary[face] == tag)
        q += f.mesh.cells[ci].area(face) * face_sigma(f.mesh, v, ci, face);
  return global_sum(q, f.mesh.comm);
}
double sphere(int n, MPI_Comm comm, bool free_space = false, bool matrix_free = false) {
  int rank; MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? floating_shell_mesh(n, {{1., 2.}}, n, {{12, 11}}) : RawMesh{};
  if (rank == 0 && free_space) mark_free_space_boundary(raw);
  auto m = distribute(std::move(raw), comm, {{}, {12}});
  FieldOptions opts; opts.floating = {{12, 4 * pi}}; opts.free_space = free_space;
  opts.bem_matrix_free = matrix_free;
  Field f(m, 1, {}, opts);
  ParticleSet p(m); p.configure(model(opts.floating));
  p.deposit(f); f.solve();
  const double exact = free_space ? 1. : .5;
  if (!free_space) {
    PetscBool symmetric;
    PS_PETSC(MatIsSymmetric(f.system, 1e-12, &symmetric));
    check(symmetric, "merged stiffness remains symmetric", comm);
  }
  const double value = f.floating_potential.at(12), error = std::abs(value - exact);
  check(std::abs(surface_charge(f, p, 12) - 4 * pi) < 2e-8,
        "consistent body flux equals prescribed charge", comm);
  check(f.algebra_nodes == m.global_nodes - f.floating_nodes.at(12) + 1,
        "exactly one DOF per conductor", comm);
  double spread = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    if (f.floating_node_tags.count(m.nodes[i].gid)) spread = std::max(spread, std::abs(f.potential[i] - value));
  check(spread == 0, "surface potential is identical at every body node", comm);
  if (!rank) std::cout << std::setprecision(17) << "floating_sphere n=" << n
    << " free_space=" << free_space << " matrix_free=" << matrix_free
    << " V=" << value << " error=" << error << " iterations=" << f.iterations << '\n';
  return error;
}
void capacitance(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  // Inner ball a=1, conducting shell [2,2.2], grounded wall c=3.
  auto m = distribute(rank == 0 ? floating_shell_mesh(12, {{1., 2.}, {2.2, 3.}}, 12,
                         {{12, 13}, {13, 11}}) : RawMesh{}, comm, {{}, {12, 13}});
  FieldOptions opts; opts.floating = {{12, 0}, {13, 0}};
  Field f(m, 1, {}, opts);
  ParticleSet p(m); p.configure(model(opts.floating));
  std::array<std::array<double, 2>, 2> elastance{};
  for (int col = 0; col < 2; ++col) {
    p.floating_charge[12] = rank == 0 && col == 0 ? 1 : 0;
    p.floating_charge[13] = rank == 0 && col == 1 ? 1 : 0;
    p.deposit(f); f.solve();
    for (int row = 0; row < 2; ++row) {
      elastance[row][col] = f.floating_potential.at(12 + row);
      check(std::abs(surface_charge(f, p, 12 + row) - (row == col ? 1. : 0.)) < 2e-9,
            "independent body Gauss/charge constraints", comm);
    }
  }
  const double outer = (1 / 2.2 - 1. / 3) / (4 * pi);
  const double inner = .5 / (4 * pi);
  check(std::abs(elastance[0][0] / (inner + outer) - 1) < .025 &&
        std::abs(elastance[1][1] / outer - 1) < .025 &&
        std::abs(elastance[0][1] - elastance[1][0]) < 2e-11,
        "two-sphere analytic elastance and reciprocity", comm);
  const double determinant = elastance[0][0] * elastance[1][1] -
                             elastance[0][1] * elastance[1][0];
  const std::array<double, 4> capacitance{elastance[1][1] / determinant,
      -elastance[0][1] / determinant, -elastance[1][0] / determinant,
      elastance[0][0] / determinant};
  const std::array<double, 4> exact{1 / inner, -1 / inner, -1 / inner, 1 / inner + 1 / outer};
  for (int i = 0; i < 4; ++i)
    check(std::abs(capacitance[i] / exact[i] - 1) < .003,
          "two-sphere analytic capacitance matrix", comm);
  if (!rank) std::cout << "PASS floating_capacitance S=" << elastance[0][0] << ','
    << elastance[0][1] << ',' << elastance[1][0] << ',' << elastance[1][1] << '\n';
  if (!rank) std::cout << "floating_capacitance C=" << capacitance[0] << ',' << capacitance[1]
    << ',' << capacitance[2] << ',' << capacitance[3] << '\n';
}
void plane(MPI_Comm comm, const std::string &directory) {
  int rank; MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{};
  for (auto &face : raw.faces) if (face.second == 10) face.second = 12;
  if (!rank) {
    std::filesystem::create_directories(directory);
    write_gmsh(raw, directory + "/plate.msh");
    raw = read_gmsh(directory + "/plate.msh");
  }
  auto m = distribute(std::move(raw), comm, {{1, 1, 0}, {12}});
  FieldOptions opts; opts.floating = {{12, .3}};
  Field f(m, 1, {}, opts);
  auto physics = model(opts.floating);
  physics.surfaces[12].emitted_species = 0;
  physics.surfaces[12].photo_flux = 1;
  physics.surfaces[12].thermal_flux = 1;
  physics.surface_charging_factor = 2; // Every charge the body collects or emits counts twice.
  ParticleSet p(m); p.configure(physics);
  p.deposit(f); f.solve();
  check(std::abs(f.floating_potential.at(12) - .3) < 2e-10,
        "lateral-periodic floating plate capacitance", comm);
  for (const auto &c : m.cells) {
    std::array<double, 4> q; q.fill(.8 * c.volume / 4); f.add(c, q);
  }
  f.assemble_load(); f.solve();
  check(std::abs(f.floating_potential.at(12) - .7) < 2e-10,
        "adjacent plasma nodal loads contribute to merged row", comm);
  // Actual surface-transfer paths, including emitted particles; no nodal sheet.
  const double initial = p.plasma_charge() + p.surface_charge();
  p.advance(f, .02, 1);
  p.deposit(f); f.solve(); p.finish_step(f);
  check(global_sum(double(p.emitted), comm) > 0 &&
            std::abs(p.plasma_charge() + p.surface_charge() + global_sum(p.electrode_charge, comm) -
                     global_sum(p.external_charge, comm) - initial) < 1e-11,
        "accelerated body charge is accounted as external", comm);
  // Half of what the body gained came with particles, the other half is the excess.
  check(std::abs(global_sum(p.external_charge, comm) - (p.body_charges().at(12) - .3) / 2) < 1e-11,
        "births on a floating body count twice", comm);
  bool collection_sign = true, emission_sign = true;
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face) if (m.cells[ci].boundary[face] == 12) {
      auto rng = Random::particle(physics.seed, 4 * m.cells[ci].id + face);
      V3 x{}; for (int i = 0; i < 4; ++i) if (i != face) x = x + (1. / 3) * m.cells[ci].x[i];
      const double before = p.floating_charge.at(12);
      p.surface_transfer(ci, face, x, -.001);
      const double collected = p.floating_charge.at(12);
      collection_sign = collection_sign && std::abs(collected - before + .002) < 1e-14;
      std::vector<Flight> born;
      const int emitted = p.physics.surface(m.cells[ci].boundary[face]).emitted_species;
      p.emit_electrons(ci, face, x, 0, emitted, p.emission(emitted, 1), 1, rng, nullptr, born);
      double emitted_charge = 0;
      for (const auto &particle : born) emitted_charge += p.charge(particle) * particle.weight;
      emission_sign = emission_sign &&
          std::abs(p.floating_charge.at(12) - collected + 2 * emitted_charge) < 1e-14;
      for (const auto &electron : born)
        p.particles.push_back(p.create_particle(ci, electron.species, electron.x, electron.v, electron.weight));
    }
  // Check each transfer before their charges can cancel. The field-flux check
  // below alone also accepts a consistently corrupted body-charge ledger.
  check(collection_sign, "collected particle charge credits the floating body with its sign", comm);
  check(emission_sign, "emitted particle charge debits the floating body with its sign", comm);
  double sheet = 0;
  for (const auto &c : p.surface) for (const auto &face : c) for (double q : face) sheet += std::abs(q);
  check(sheet == 0 && p.count() > 0, "emission/absorption debit body, never node-local sheet", comm);
  p.deposit(f); f.solve();
  check(std::abs(surface_charge(f, p, 12) - p.body_charges().at(12)) < 2e-9,
        "charged emitting body flux", comm);
  const auto before = f.floating_potential;
  BalanceOptions balance; balance.min_improvement = 0; rebalance(m, p, f, balance, true);
  p.deposit(f); f.solve();
  check(std::abs(before.at(12) - f.floating_potential.at(12)) < 2e-10,
        "body mapping survives repartition", comm);
  if (!rank) std::filesystem::create_directories(directory);
  MPI_Barrier(comm);
  RunState run; run.physics = p.physics; run.field = opts; run.epsilon = 1;
  const auto path = directory + "/floating.h5";
  write_state(m, f, p, run, path);
  const auto restored = read_run_state(path, comm);
  auto next = read_mesh_state(path, comm);
  Field rf(next, 1, {}, restored.field);
  ParticleSet rp(next); rp.configure(restored.physics); restore_state(path, rp, rf);
  check(restored.physics.surface_charging_factor == 2 &&
        std::abs(rp.body_charges().at(12) - p.body_charges().at(12)) < 1e-14 &&
        std::abs(rf.floating_potential.at(12) - f.floating_potential.at(12)) < 2e-10,
        "checkpoint charge and potential", comm);
  rp.deposit(rf); rf.solve();
  check(std::abs(rf.floating_potential.at(12) - f.floating_potential.at(12)) < 2e-10,
        "checkpoint solve continuation", comm);
  if (!rank) std::cout << "PASS floating_periodic_sources_repartition_restart\n";
}
void singular(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  for (bool background : {false, true}) {
    auto raw = rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{};
    for (auto &face : raw.faces) {
      if (face.second == 10) face.second = 12;
      if (face.second == 11) face.second = 13;
    }
    auto m = distribute(std::move(raw), comm, {{1, 1, 0}, {12, 13}});
    FieldOptions opts; opts.floating = {{12, .3}, {13, background ? 0. : -.3}};
    opts.neutralizing_background = background;
    Field f(m, 1, {}, opts); f.assemble_load(); f.solve();
    check(f.singular && std::abs(f.floating_potential.at(12) - f.floating_potential.at(13) -
          (background ? .15 : .3)) < 2e-10, "singular floating gauge and charge compatibility", comm);
    if (!background) {
      f.floating_charge[13] = 0;
      bool rejected = false;
      try { f.solve(); } catch (const std::exception &) { rejected = true; }
      check(rejected, "non-neutral singular floating system must reject", comm);
    }
  }
  if (!rank) std::cout << "PASS floating_singular_compatibility_background\n";
}
void periodic_hole(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (!rank) {
    auto cube = make_slab(8, 0, 1, false);
    std::map<std::array<PetscInt, 3>, int> incidence;
    std::map<PetscInt, PetscInt> used;
    for (const auto &c : cube.cells) {
      V3 x{}; for (auto v : c.v) x = x + .25 * cube.points[v];
      if (x[0] > .25 && x[0] < .75 && x[1] > .25 && x[1] < .75 && x[2] > .25 && x[2] < .75) continue;
      raw.cells.push_back(c);
      for (auto v : c.v) used.emplace(v, 0);
      for (int face = 0; face < 4; ++face) {
        std::array<PetscInt, 3> key; int j = 0;
        for (int i = 0; i < 4; ++i) if (i != face) key[j++] = c.v[i];
        std::sort(key.begin(), key.end()); ++incidence[key];
      }
    }
    for (auto &v : used) { v.second = raw.points.size(); raw.points.push_back(cube.points[v.first]); }
    for (auto &c : raw.cells) for (auto &v : c.v) v = used.at(v);
    for (const auto &entry : incidence) if (entry.second == 1) {
      auto key = entry.first;
      for (auto &v : key) v = used.at(v);
      const auto outer = cube.faces.find(entry.first);
      raw.faces[key] = outer == cube.faces.end() ? 12 : outer->second;
    }
  }
  auto m = distribute(std::move(raw), comm, {{1, 1, 1}, {12}});
  FieldOptions opts; opts.floating = {{12, .4}}; opts.neutralizing_background = true;
  Field f(m, 1, {}, opts); ParticleSet p(m); p.configure(model(opts.floating));
  p.deposit(f); f.solve();
  check(f.singular && std::abs(f.neutralizing_charge + .4) < 1e-12 &&
        std::abs(surface_charge(f, p, 12) - .4) < 2e-9,
        "triply-periodic body Gauss law with neutralizing plasma background", comm);
  if (!rank) std::cout << "PASS floating_triply_periodic_hole\n";
}
}
void verify_floating(MPI_Comm comm, const std::string &directory) {
  const double coarse = sphere(4, comm), fine = sphere(8, comm), finest = sphere(12, comm);
  check(fine < coarse * .35 && finest < fine * .55 && finest < .001,
        "grounded spherical capacitor h convergence", comm);
  const double open_coarse = sphere(2, comm, true, false), open_fine = sphere(3, comm, true, false),
               open_matrix_free = sphere(2, comm, true, true);
  check(open_coarse < .04 && open_fine < .02 && open_fine < .6 * open_coarse &&
        std::abs(open_matrix_free - open_coarse) < 1e-10,
        "dense and matrix-free free-space sphere convergence", comm);
  capacitance(comm);
  plane(comm, directory);
  singular(comm);
  periodic_hole(comm);
  int rank; MPI_Comm_rank(comm, &rank);
  if (!rank) std::cout << "FLOATING CONDUCTOR VERIFICATIONS PASSED\n";
}
}
