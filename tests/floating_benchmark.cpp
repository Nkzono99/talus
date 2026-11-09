#include "plasmasim/floating_verification.hpp"
#include "plasmasim/particles.hpp"
#include "plasmasim/parallel.hpp"
#include <iostream>
#include <iomanip>

int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
  int rank; MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  try {
    PetscInt n = 41, radial = 4, steps = 10;
    PS_PETSC(PetscOptionsGetInt(nullptr, nullptr, "-body_n", &n, nullptr));
    PS_PETSC(PetscOptionsGetInt(nullptr, nullptr, "-radial", &radial, nullptr));
    PS_PETSC(PetscOptionsGetInt(nullptr, nullptr, "-steps", &steps, nullptr));
    ps::require(n > 0 && radial > 0 && steps > 1, "Positive benchmark sizes required");
    {
      double start = MPI_Wtime();
      auto m = ps::distribute(rank == 0 ? ps::floating_shell_mesh(n, {{1., 2.}}, radial, {{12, 11}})
                                       : ps::RawMesh{}, PETSC_COMM_WORLD, {{}, {12}});
      const double mesh_seconds = ps::global_max(MPI_Wtime() - start, m.comm);
      ps::FieldOptions opts; opts.floating = {{12, 1.}};
      PetscBool block = PETSC_TRUE;
      PS_PETSC(PetscOptionsGetBool(nullptr, nullptr, "-body_block_pc", &block, nullptr));
      opts.floating_block_pc = block;
      start = MPI_Wtime();
      PetscBool set;
      PS_PETSC(PetscOptionsHasName(nullptr, nullptr, "-ksp_initial_guess_nonzero", &set));
      if (!set) PS_PETSC(PetscOptionsSetValue(nullptr, "-ksp_initial_guess_nonzero", "true"));
      ps::Field f(m, 1, {}, opts); f.setup_solver();
      const double setup_seconds = ps::global_max(MPI_Wtime() - start, m.comm);
      MatInfo info; PS_PETSC(MatGetInfo(f.system, MAT_GLOBAL_SUM, &info));
      PetscInt first, last, row_nz = 0;
      PS_PETSC(MatGetOwnershipRange(f.system, &first, &last));
      const auto row = f.floating_dof.at(12);
      if (first <= row && row < last) {
        PetscInt count;
        PS_PETSC(MatGetRow(f.system, row, &count, nullptr, nullptr));
        row_nz = count;
        PS_PETSC(MatRestoreRow(f.system, row, &count, nullptr, nullptr));
      }
      const double body_row_nz = ps::global_sum(row_nz, m.comm);
      double total = 0, iters = 0;
      for (int step = 0; step < steps; ++step) {
        f.clear_load(); f.assemble_load(); f.floating_charge[12] = 1 + .01 * step;
        start = MPI_Wtime(); f.solve();
        const double seconds = ps::global_max(MPI_Wtime() - start, m.comm);
        if (step) { total += seconds; iters += f.iterations; }
        if (!rank) std::cout << "solve step=" << step << " iterations=" << f.iterations
                            << " seconds=" << seconds << " V=" << f.floating_potential.at(12) << '\n';
      }
      const double rss = ps::global_max(ps::peak_rss_bytes(), m.comm);
      if (!rank) std::cout << std::setprecision(17) << "FLOATING_BENCHMARK body_nodes=" << f.floating_nodes.at(12)
        << " cells=" << m.global_cells << " algebra_nodes=" << f.algebra_nodes
        << " matrix_nz=" << info.nz_used << " body_row_nz=" << body_row_nz
        << " mesh_seconds=" << mesh_seconds << " setup_seconds=" << setup_seconds
        << " warm_iterations=" << iters / (steps - 1) << " warm_seconds=" << total / (steps - 1)
        << " max_rank_peak_rss=" << rss << '\n';
    }
    PetscFinalize(); return 0;
  } catch (const std::exception &e) {
    std::cerr << "floating benchmark rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(PETSC_COMM_WORLD, 1); return 1;
  }
}
