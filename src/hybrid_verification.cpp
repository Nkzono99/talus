#include "plasmasim/output.hpp"
#include "plasmasim/parallel.hpp"
#include <algorithm>
#include <iostream>

namespace ps {
namespace {
void check(bool ok, const char *message, MPI_Comm comm) {
  int local = ok, all = 0;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all, std::string("Hybrid verification failed: ") + message);
}
void compare_meshes(int n, bool dielectric, MeshOptions options, bool free_space, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  RawMesh raw;
  if (!rank)
    raw = make_slab(n, .08, 1.7, dielectric);
  if (free_space)
    for (auto &face : raw.faces)
      if (face.second != 30)
        face.second = 50;
  auto reference = distribute(std::move(raw), comm, options);
  auto distributed = distribute_slab(n, .08, 1.7, dielectric, comm, options, free_space);
  bool same = reference.global_nodes == distributed.global_nodes &&
              reference.global_vertices == distributed.global_vertices &&
              reference.owned_nodes == distributed.owned_nodes &&
              reference.cell_offsets == distributed.cell_offsets &&
              reference.cells.size() == distributed.cells.size() &&
              std::abs(reference.hmin - distributed.hmin) < 1e-14;
  check(same, "distributed mesh sizes/partition", comm);
  for (std::size_t i = 0; i < reference.cells.size(); ++i) {
    const auto &a = reference.cells[i], &b = distributed.cells[i];
    if (same && (a.id != b.id || a.gid != b.gid || a.x != b.x || a.grad != b.grad ||
                 a.boundary != b.boundary || a.neighbor_shift != b.neighbor_shift))
      std::cerr << "mesh difference rank=" << rank << " n=" << n << " i=" << i << " ids=" << a.id
                << ',' << b.id << " gids=" << (a.gid == b.gid) << " x=" << (a.x == b.x)
                << " grad=" << (a.grad == b.grad) << " boundary=" << (a.boundary == b.boundary)
                << " shift=" << (a.neighbor_shift == b.neighbor_shift) << '\n';
    same = same && a.id == b.id && a.order == b.order && a.gid == b.gid && a.vertex == b.vertex &&
           a.neighbor_order == b.neighbor_order && a.neighbor_rank == b.neighbor_rank &&
           a.neighbor_cell == b.neighbor_cell && a.boundary == b.boundary &&
           a.node_boundary == b.node_boundary && a.material == b.material && a.x == b.x &&
           a.grad == b.grad && a.volume == b.volume && a.neighbor_shift == b.neighbor_shift;
  }
  check(same, "distributed geometry, field DOFs, face adjacency and periodic shifts", comm);
  if (!rank)
    std::cout << "PASS distributed_mesh n=" << n << " dielectric=" << dielectric
              << " periodic=" << options.periodic[0] << options.periodic[1] << options.periodic[2]
              << " free_space=" << free_space << '\n';
}
void matrix_free(MPI_Comm comm) {
  auto mesh = distribute_slab(2, .06, 1.5, true, comm, {}, true);
  FieldOptions options;
  options.free_space = true;
  Field dense(mesh, 4, {}, options);
  options.bem_matrix_free = true;
  options.bem_max_faces = 1; // Dense allocation limit is irrelevant here.
  Field streamed(mesh, 4, {}, options);
  for (const auto &c : mesh.cells) {
    std::array<double, 4> load{};
    for (int i = 0; i < 4; ++i)
      load[i] = c.volume * (.1 + c.center()[0] * c.center()[2]) / 4;
    dense.add(c, load);
    streamed.add(c, load);
  }
  dense.assemble_load();
  streamed.assemble_load();
  dense.solve();
  streamed.solve();
  double error = 0;
  for (std::size_t i = 0; i < dense.potential.size(); ++i)
    error = finite_max(error, std::abs(dense.potential[i] - streamed.potential[i]));
  for (std::size_t i = 0; i < dense.electric.size(); ++i)
    error = finite_max(error, norm(dense.electric[i] - streamed.electric[i]));
  error = global_max(error, comm);
  const double energy_error = std::abs(dense.energy() - streamed.energy());
  check(error < 1e-8 && energy_error < 1e-9 && streamed.relative_residual < 1e-8,
        "matrix-free potential, field, energy and true residual", comm);
  if (!mesh.rank)
    std::cout << "PASS matrix_free_exterior max_field_error=" << error
              << " energy_error=" << energy_error << " residual=" << streamed.relative_residual
              << '\n';
}
void emission_order(MPI_Comm comm) {
  auto mesh = distribute_slab(4, 0, 1, false, comm);
  Field field(mesh);
  for (auto &e : field.electric) e = {};
  Physics model;
  Species primary;
  primary.name = "primary"; primary.ppc = 0; primary.density = 0;
  primary.macro_weight = .01;
  auto secondary = primary;
  secondary.name = "secondary"; secondary.mass = 1e6;
  model.species = {primary, secondary};
  SurfaceLaw law;
  law.yield_max = 1; law.yield_peak_energy = 2;
  law.secondary_temperature = .03; law.emitted_species = 1;
  model.surfaces[20] = law;
  ParticleSet forward(mesh), reverse(mesh);
  forward.configure(model); reverse.configure(model);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int j = 0; j < 3; ++j) {
      const auto x = mesh.cells[ci].center();
      const V3 v{-2., .005 * j, .003 * j};
      forward.particles.push_back(forward.create_particle(ci, 0, x, v, .01));
      reverse.particles.push_back(reverse.create_particle(ci, 0, x, v, .01));
    }
  std::reverse(reverse.particles.begin(), reverse.particles.end());
  forward.advance(field, .6, 1); forward.finish_step(field);
  reverse.advance(field, .6, 1); reverse.finish_step(field);
  const auto less = [](const Particle &a, const Particle &b) { return a.id < b.id; };
  std::sort(forward.particles.begin(), forward.particles.end(), less);
  std::sort(reverse.particles.begin(), reverse.particles.end(), less);
  bool same = forward.particles.size() == reverse.particles.size() &&
              forward.birth_counter == reverse.birth_counter;
  std::uint64_t fingerprint = 0;
  for (std::size_t i = 0; same && i < forward.particles.size(); ++i) {
    const auto &a = forward.particles[i], &b = reverse.particles[i];
    same = a.id == b.id && a.random_state == b.random_state && a.x == b.x && a.v == b.v &&
           a.species == b.species && a.cell == b.cell;
    fingerprint ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0] ^ a.random_state[1];
  }
  const double emitted = global_sum(forward.emitted, comm);
  check(same && emitted > 100,
        "secondary IDs/RNG/trajectories independent of input and migration arrival order", comm);
  MPI_Allreduce(MPI_IN_PLACE, &fingerprint, 1, MPI_UINT64_T, MPI_BXOR, comm);
  const auto count = forward.count();
  if (!mesh.rank)
    std::cout << "PASS secondary_birth_order count=" << count << " fingerprint=" << fingerprint << '\n';
}
void source_order(MPI_Comm comm) {
  auto mesh = distribute_slab(6, 0, 1, false, comm);
  Field field(mesh);
  std::fill(field.electric.begin(), field.electric.end(), V3{.1, -.2, .3});
  Physics model;
  Species electron, ion;
  electron.name = "electron"; electron.ppc = 0; electron.macro_weight = 1e-4;
  electron.inflow_tags = {11}; electron.drift = {.2, -.1, -.7};
  ion = electron; ion.name = "ion"; ion.charge = 1; ion.mass = 25;
  model.species = {electron, ion}; model.magnetic = {.1, .2, .3};
  auto &law = model.surfaces[10];
  law.photo_flux = .7; law.thermal_flux = .4; law.emitted_species = 0;
  law.photo_temperature = .2; law.thermal_temperature = .1;
  ParticleSet serial(mesh), reversed(mesh);
  serial.configure(model); reversed.configure(model);
#ifdef _OPENMP
  const int threads = thread_count();
  omp_set_num_threads(1);
#endif
  serial.inject_sources(field, .2, 17);
#ifdef _OPENMP
  omp_set_num_threads(threads);
#endif
  reversed.inject_sources(field, .2, 17, true);
  bool same = serial.particles.size() == reversed.particles.size() &&
              serial.birth_counter == reversed.birth_counter && serial.surface == reversed.surface &&
              serial.external_charge == reversed.external_charge && serial.external_energy == reversed.external_energy &&
              serial.emitted_energy == reversed.emitted_energy && serial.electrode_charge == reversed.electrode_charge &&
              serial.injected == reversed.injected && serial.emitted == reversed.emitted;
  std::uint64_t fingerprint = 0;
  for (std::size_t i = 0; same && i < serial.particles.size(); ++i) {
    const auto &a = serial.particles[i], &b = reversed.particles[i];
    same = a.id == b.id && a.random_state == b.random_state && a.x == b.x && a.v == b.v &&
           a.species == b.species && a.cell == b.cell && a.remaining == b.remaining &&
           a.end_kick == b.end_kick && a.segment_electric == b.segment_electric;
    fingerprint ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0] ^ a.random_state[1];
  }
  const auto count = serial.count();
  check(same && count > 1000, "source births/IDs/ledgers independent of threads and face traversal", comm);
  MPI_Allreduce(MPI_IN_PLACE, &fingerprint, 1, MPI_UINT64_T, MPI_BXOR, comm);
  if (!mesh.rank)
    std::cout << "PASS source_birth_order count=" << count << " fingerprint=" << fingerprint << '\n';
}
} // namespace
void verify_hybrid(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  int main_thread = 0;
  MPI_Is_thread_main(&main_thread);
  check(main_thread, "MPI calls use initial thread", comm);
  std::vector<int> used(thread_count(), 0);
  parallel_for(1024, [&](std::size_t) {
#ifdef _OPENMP
  // Atomic writes make this an actual execution check, including small CI runs.
#pragma omp atomic write
    used[omp_get_thread_num()] = 1;
#else
    used[0]=1;
#endif
  });
  int active = 0;
  for (int n : used)
    active += n;
  check(active == thread_count(), "requested OpenMP team executes work", comm);
  bool caught = false;
  try {
    parallel_for(512, [](std::size_t i) {
      if (i == 257)
        throw std::runtime_error("worker error");
    });
  } catch (const std::runtime_error &e) {
    caught = std::string(e.what()) == "worker error";
  }
  check(caught, "worker exception propagated to initial thread", comm);
  for (int n : {2, 4, 6}) {
    compare_meshes(n, true, {}, false, comm);
    compare_meshes(n, true, {{1, 1, 0}}, false, comm);
    compare_meshes(n, false, {{1, 1, 1}}, false, comm);
  }
  compare_meshes(4, true, {}, true, comm);
  matrix_free(comm);
  emission_order(comm);
  source_order(comm);
  if (!rank)
    std::cout << "HYBRID VERIFICATIONS PASSED threads=" << active << '\n';
}
} // namespace ps
