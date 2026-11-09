#include "plasmasim/output.hpp"
#include "plasmasim/parallel.hpp"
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
  if (!rank)
    std::cout << "HYBRID VERIFICATIONS PASSED threads=" << active << '\n';
}
} // namespace ps
