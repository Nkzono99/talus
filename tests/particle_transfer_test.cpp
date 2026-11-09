#include "plasmasim/parallel.hpp"
#include "plasmasim/particles.hpp"
#include <algorithm>
#include <iostream>

int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
  try {
    using namespace ps;
    const std::size_t number = argc > 1 ? std::stoull(argv[1]) : 1024;
    require(number > 0 && number < (std::uint64_t{1} << 32), "Invalid transfer test count");
    int rank, size;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    require(size == 2, "particle_transfer_test requires exactly two MPI ranks");
    {
      MeshOptions options;
      options.periodic = {1, 1, 1};
      auto mesh = distribute_slab(2, 0, 1, false, PETSC_COMM_WORLD, options);
      ParticleSet set(mesh);
      Physics physics;
      Species species;
      species.name = "test"; species.ppc = 0; species.macro_weight = 1;
      physics.species = {species};
      set.configure(physics);
      V3 destination{};
      if (rank == 0) {
        int cell = -1, face = -1;
        for (std::size_t ci = 0; ci < mesh.cells.size() && cell < 0; ++ci)
          for (int f = 0; f < 4; ++f)
            if (mesh.cells[ci].neighbor_rank[f] == 1 && mesh.cells[ci].boundary[f] == 0) {
              cell = ci; face = f; break;
            }
        require(cell >= 0, "Missing internal rank boundary in transfer test");
        const auto &c = mesh.cells[cell];
        V3 center{};
        for (int j = 0; j < 4; ++j) if (j != face) center = center + (1./3) * c.x[j];
        const auto normal = c.outward(face);
        const double distance = 1e-5 * mesh.hmin;
        const auto start = center - distance * normal, velocity = (2 * distance) * normal;
        destination = center + distance * normal;
        set.particles.reserve(number);
        for (std::size_t i = 0; i < number; ++i) {
          auto p = set.create_particle(cell, 0, start, velocity, 1. / number);
          // Preserve genuine unique IDs and random states across the transfer.
          set.particles.push_back(p);
        }
      }
      MPI_Bcast(destination.data(), 3, MPI_DOUBLE, 0, mesh.comm);
      std::uint64_t before[2]{}, after[2]{};
      for (const auto &p : set.particles) { before[0] += p.id; before[1] ^= p.random_state[0]; }
      MPI_Allreduce(MPI_IN_PLACE, &before[0], 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
      MPI_Allreduce(MPI_IN_PLACE, &before[1], 1, MPI_UINT64_T, MPI_BXOR, mesh.comm);
      set.drift(1.);
      require(set.particles.size() == (rank == 1 ? number : 0), "Transfer lost particles");
      double error = 0;
      for (const auto &p : set.particles) {
        error = finite_max(error, norm(p.x - destination));
        require(p.remaining == 0 && p.wall_state == -1, "Incomplete migrated particle");
        after[0] += p.id; after[1] ^= p.random_state[0];
      }
      MPI_Allreduce(MPI_IN_PLACE, &after[0], 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
      MPI_Allreduce(MPI_IN_PLACE, &after[1], 1, MPI_UINT64_T, MPI_BXOR, mesh.comm);
      require(before[0] == after[0] && before[1] == after[1], "Transfer corrupted IDs/RNG");
      require(global_max(error, mesh.comm) < 1e-12 &&
              global_sum(set.migrations, mesh.comm) == number, "Transfer trajectory mismatch");
      const double peak = global_max(peak_rss_bytes(), mesh.comm);
      if (rank == 0)
        std::cout << "PASS particle_transfer count=" << number << " record_bytes=" << sizeof(Particle)
                  << " message_bytes=" << number * sizeof(Particle) << " peak_rss=" << peak << '\n';
    }
    PetscFinalize();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    MPI_Abort(PETSC_COMM_WORLD, 1);
    return 1;
  }
}
