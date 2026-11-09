// Paired EMA cost measurement: same process, mesh, particles, solver and nodes.
// Run through the scheduler. No snapshot/checkpoint I/O inside timed intervals.
#include "plasmasim/state_io.hpp"
#include "plasmasim/balance.hpp"
#include "plasmasim/parallel.hpp"
#include <iomanip>
#include <iostream>

int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  int rank;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  try {
    char restart[4096] = "";
    PetscOptionsGetString(nullptr, nullptr, "-benchmark_restart", restart, sizeof(restart), nullptr);
    PetscInt steps = 200, warmup = 20;
    PetscOptionsGetInt(nullptr, nullptr, "-benchmark_steps", &steps, nullptr);
    PetscOptionsGetInt(nullptr, nullptr, "-benchmark_warmup", &warmup, nullptr);
    ps::require(steps > 0 && warmup >= 0, "Invalid benchmark steps");
    for (int every : {0, 1, 10, 0}) {
      ps::RunState run;
      ps::MeshOptions mesh_options;
      mesh_options.periodic = {1, 1, 0};
      if (*restart) run = ps::read_run_state(restart, PETSC_COMM_WORLD);
      else {
        run.dt = .00892857142857;
        ps::Species electron, ion;
        electron.name = "electron"; electron.ppc = 10; electron.density = 348.44444444444444;
        electron.inflow_tags = {11};
        ion = electron; ion.name = "ion"; ion.charge = 1; ion.mass = 1836;
        ion.temperature = {.1, .1, .1};
        run.physics.species = {electron, ion};
      }
      auto mesh = *restart ? ps::read_mesh_state(restart, PETSC_COMM_WORLD)
                           : ps::distribute_slab(56, 0, 1, true, PETSC_COMM_WORLD, mesh_options);
      run.field.warm_start = true;
      ps::Field field(mesh, run.epsilon,
          [&](const ps::Node &node) { return node.boundary == 10 ? run.bottom : run.top; }, run.field);
      field.setup_solver();
      ps::ParticleSet p(mesh);
      if (*restart) { p.configure(run.physics); ps::restore_state(restart, p, field); }
      else {
        p.initialize(run.physics);
        ps::rebalance(mesh, p, field, ps::BalanceOptions{}, true);
        p.deposit(field); field.solve();
      }
      p.averages.reset(mesh, p.physics.species.size(), {every ? 1. : 0., 0., every ? every : 1},
                       run.step, run.step * run.dt);
      const auto initial_count = p.count();
      double elapsed = 0, diagnostic = 0;
      std::uint64_t particle_steps = 0;
      for (int j = 1; j <= warmup + steps; ++j) {
        const int step = run.step + j;
        MPI_Barrier(mesh.comm);
        const double start = MPI_Wtime();
        p.advance(field, run.dt, step);
        p.deposit(field, p.averages.due(step, step * run.dt) ? &p.averages.deposition : nullptr);
        field.solve(); p.finish_step(field);
        p.observables.sample(field, p, step * run.dt, run.dt);
        const double begin_ema = MPI_Wtime();
        p.averages.sample(field, p, step, run.dt);
        const double end = MPI_Wtime();
        const double step_time = ps::global_max(end - start, mesh.comm);
        const double ema_time = ps::global_max(end - begin_ema, mesh.comm);
        const auto count = p.count();
        if (j > warmup) { elapsed += step_time; diagnostic += ema_time; particle_steps += count; }
      }
      const double mean = particle_steps / static_cast<double>(steps);
      const auto &a = p.averages;
      std::size_t scalars = a.potential.capacity() + a.cells.capacity() + a.deposition.capacity() +
                            a.surface_geometry.area.capacity() + a.surface_geometry.body_area.capacity();
      for (const auto &face : a.faces) scalars += face.second.capacity();
      const double array_bytes = ps::global_sum(static_cast<double>(sizeof(double) * scalars +
          sizeof(std::size_t) * a.surface_geometry.stencil.capacity()), mesh.comm);
      const double face_count = ps::global_sum(static_cast<double>(a.faces.size()), mesh.comm);
      if (!rank) std::cout << std::setprecision(17) << "EMA_BENCHMARK every=" << every
        << " ranks=" << mesh.size << " threads=" << ps::thread_count()
        << " steps=" << steps << " warmup=" << warmup << " initial_particles=" << initial_count
        << " mean_particles=" << mean << " cells=" << mesh.global_cells
        << " advance_seconds=" << elapsed << " ema_sample_seconds=" << diagnostic
        << " ns_per_particle_step=" << elapsed * 1e9 / particle_steps
        << " ema_array_bytes_per_cell=" << array_bytes / mesh.global_cells
        << " ema_faces=" << face_count << std::endl;
    }
    PetscFinalize();
  } catch (const std::exception &e) {
    std::cerr << "EMA benchmark: " << e.what() << '\n';
    MPI_Abort(PETSC_COMM_WORLD, 1);
  }
}
