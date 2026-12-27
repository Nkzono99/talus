#include "talus/floating_verification.hpp"
#include "talus/parallel.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace ps;
namespace {
RawMesh column() {
  // Reduced exp/sheath-wall geometry: periodic 1x1, dielectric [-1,0],
  // plasma [0,12], dz=.25; insulating back, fixed-flux reservoir at the top.
  constexpr int nx = 2, nz = 52;
  RawMesh m;
  const auto id = [](int i, int j, int k) -> PetscInt { return (k * 3 + j) * 3 + i; };
  for (int k = 0; k <= nz; ++k)
    for (int j = 0; j <= nx; ++j)
      for (int i = 0; i <= nx; ++i) m.points.push_back({i / 2., j / 2., -.1e1 + .25 * k});
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < nx; ++j)
      for (int i = 0; i < nx; ++i) {
        std::array<int, 3> perm{0, 1, 2};
        do {
          std::array<int, 3> v{i, j, k};
          RawCell c;
          c.material = k < 4 ? 2 : 1;
          c.v[0] = id(i, j, k);
          for (int a = 0; a < 3; ++a) {
            ++v[perm[a]];
            c.v[a + 1] = id(v[0], v[1], v[2]);
          }
          m.cells.push_back(c);
        } while (std::next_permutation(perm.begin(), perm.end()));
      }
  for (const auto &c : m.cells)
    for (int f = 0; f < 4; ++f) {
      std::array<PetscInt, 3> face{};
      int next = 0;
      for (int i = 0; i < 4; ++i) if (i != f) face[next++] = c.v[i];
      std::sort(face.begin(), face.end());
      for (auto ztag : {std::pair<double, int>{-1, 20}, {0, 30}, {12, 11}}) {
        bool same = true;
        for (auto v : face) same = same && m.points[v][2] == ztag.first;
        if (same) m.faces[face] = ztag.second;
      }
    }
  return m;
}
RawMesh dielectric_sphere() {
  // Keep the dielectric model of exp/sphere: locally deposited sheet charge
  // at tag 30, material 2 inside, material 1 outside, phi=0 at outer tag 11.
  auto m = floating_shell_mesh(4, {{1, 4}}, 12, {{30, 11}});
  const PetscInt center = m.points.size();
  m.points.push_back({0, 0, 0});
  for (const auto &face : m.faces)
    if (face.second == 30)
      m.cells.push_back({{face.first[0], face.first[1], face.first[2], center}, 2});
  return m;
}
void benchmark(bool sphere, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  MeshOptions mo;
  if (!sphere) mo.periodic = {1, 1, 0};
  RawMesh raw;
  if (!rank) raw = sphere ? dielectric_sphere() : column();
  auto mesh = distribute(std::move(raw), comm, mo);
  FieldOptions fo;
  fo.warm_start = true;
  Field f(mesh, 4, {}, fo);
  Physics model;
  Species e;
  e.name = "electron";
  e.ppc = 0; // empty start, as in the fixed-flux sheath-wall experiment
  e.macro_weight = sphere ? .02 : .001;
  e.inflow_tags = {11};
  Species ion = e;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = 100;
  model.species = {e, ion};
  model.floating = fo.floating;
  model.seed = 75421;
  ParticleSet p(mesh);
  p.initialize(model);
  p.deposit(f);
  f.solve();
  const double dt = .05;
  const int steps = sphere ? 6000 : 16000;
  std::array<double, 4> block{};
  std::array<int, 4> samples{};
  double error = 0, residual = 0, first_qe = 0, first_qi = 0, last_qe = 0, last_qi = 0;
  std::ofstream trace;
  if (!rank) {
    trace.open(sphere ? "sphere.csv" : "sheath.csv");
    trace << std::setprecision(17) << "step,time,wall_phi,particles,charge_defect,residual\n";
  }
  for (int step = 1; step <= steps; ++step) {
    p.advance(f, dt, step);
    p.deposit(f);
    f.solve();
    p.finish_step(f);
    const double defect = p.plasma_charge() + p.surface_charge() +
        global_sum(p.electrode_charge - p.external_charge, comm);
    error = finite_max(error, std::abs(defect));
    residual = finite_max(residual, f.relative_residual);
    if (step % 20 != 0) continue;
    double phi = 0, area = 0, qe = 0, qi = 0;
    const int tag = 30;
    for (const auto &c : mesh.cells) if (c.material == 1)
      for (int face = 0; face < 4; ++face) if (c.boundary[face] == tag) {
        const double a = c.area(face);
        area += a;
        for (int i = 0; i < 4; ++i) if (i != face) phi += a * f.potential[c.node[i]] / 3;
        const auto *events = &p.observables.total[p.observables.row(p.observables.index(c, face), 0)];
        qe += events[0].charge[absorbed_event];
        qi += events[1].charge[absorbed_event];
      }
    phi = global_sum(phi, comm) / global_sum(area, comm);
    qe = global_sum(qe, comm);
    qi = global_sum(qi, comm);
    const auto count = p.count();
    if (!rank) trace << step << ',' << step * dt << ',' << phi << ',' << count << ',' << defect << ',' << f.relative_residual << '\n';
    if (step == steps / 2) { first_qe = qe; first_qi = qi; }
    if (step > steps / 2) {
      const int b = std::min(3, (step - steps / 2 - 1) * 8 / steps);
      block[b] += phi;
      ++samples[b];
    }
    last_qe = qe; last_qi = qi;
  }
  double mean = 0;
  for (int b = 0; b < 4; ++b) { block[b] /= samples[b]; mean += block[b] / 4; }
  const double electron = -(last_qe - first_qe), ion_flux = last_qi - first_qi;
  const double imbalance = std::abs(electron - ion_flux) / std::max(electron, ion_flux);
  // Planar fixed-flux Maxwell closure: exp(phi)=sqrt(me/mi), Te=Ti=1.
  // Spherical OML: exp(phi)=(1-phi)/sqrt(mi/me); bisection is independent
  // of the FEM/PIC implementation. The finite outer radius and coarse faceting
  // are deliberately retained in this reduced regression (not a convergence study).
  double reference = -std::log(10.);
  if (sphere) {
    double lo = -4, hi = 0;
    for (int i = 0; i < 80; ++i) {
      const double mid = .5 * (lo + hi);
      if (std::exp(mid) > (1 - mid) / 10) hi = mid; else lo = mid;
    }
    reference = .5 * (lo + hi);
  }
  // These are deterministic fixed-seed integration envelopes, including mesh,
  // finite-domain and transient errors; correlated time samples are NOT treated
  // as independent trials or a <1e-6 statistical confidence statement.
  const double envelope = sphere ? .30 : .25;
  const bool pass = is_finite(mean) && std::abs(mean - reference) < envelope &&
      std::abs(block[3] - block[0]) < .25 && electron > 1 && ion_flux > 1 &&
      imbalance < .12 && error < 1e-8 && residual < 2e-8;
  if (!rank) std::cout << std::setprecision(12) << (pass ? "PASS " : "FAIL ")
      << (sphere ? "closed_loop_sphere" : "closed_loop_sheath") << " mean_phi=" << mean
      << " reference=" << reference << " envelope=" << envelope << " blocks=" << block[0]
      << ',' << block[1] << ',' << block[2] << ',' << block[3] << " current_imbalance=" << imbalance
      << " charge_defect=" << error << " residual=" << residual << std::endl;
  require(pass, "Closed-loop benchmark outside its documented integration envelope");
}
}
int main(int argc, char **argv) {
  MpiRuntime runtime(argc, argv);
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  try {
    PetscBool sphere = PETSC_FALSE;
    PetscOptionsGetBool(nullptr, nullptr, "-sphere", &sphere, nullptr);
    benchmark(sphere, PETSC_COMM_WORLD);
  } catch (const std::exception &e) {
    std::cerr << e.what() << std::endl;
    MPI_Abort(PETSC_COMM_WORLD, 1);
  }
  PetscFinalize();
}
