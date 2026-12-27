// Time per particle of the pass with both half kicks, the walk and the deposition, of the deposition on its
// own and of the sort, with the scalar code and with the vector kernels, on one rank and one thread:
//   particle_benchmark [cells per edge] [particles per cell and species] [dt * cells per edge] [repeats]
// 0.4 as the third argument is an electron crossing 0.4 cubes per step.
#include "talus/parallel.hpp"
#include "talus/particle_kernels.hpp"
#include "talus/phases.hpp"
#include <cstring>
#include <iostream>
int main(int argc, char **argv) {
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  {
    const int n = argc > 1 ? std::atoi(argv[1]) : 16, ppc = argc > 2 ? std::atoi(argv[2]) : 8;
    const double dt = (argc > 3 ? std::atof(argv[3]) : .4) / n;
    const int repeats = argc > 4 ? std::atoi(argv[4]) : 10;
    ps::MeshOptions options;
    options.periodic = {1, 1, 0};
    const auto mesh = ps::distribute(ps::make_slab(n, 0, 1, false), PETSC_COMM_WORLD, options);
    ps::Field field(mesh, 4, [](const ps::Node &) { return 0.; });
    field.setup_solver();
    ps::ParticleSet start(mesh);
    start.initialize(ppc, 1, 100, 1, 42);
    start.sort_by_cell();
    auto &e = field.electric;
    for (std::size_t c = 0; c < e.size(); ++c) e[c] = {.1 * std::sin(1. * c), .1, -.1};
    std::vector<ps::Particle> result[2];
    std::cout << mesh.cells.size() << " cells, " << start.particles.size() << " particles, " << repeats << " repeats\n";
    double best[2][3];
    for (int r = 0; r < 2 * repeats; ++r) {
      const int vector = r & 1;
      ps::allow_vector_kernels(vector);
      ps::ParticleSet p(mesh);
      p.configure(start.physics);
      p.particles = start.particles;
      p.drift(dt, &field); // leaves its closing kick to the pass that is measured
      p.sort_by_cell();
      auto &clock = ps::phase_clock();
      clock.start();
      p.advance_and_deposit(field, dt, 2);
      p.deposit(field);
      p.sort_by_cell();
      clock.stop();
      const ps::Phase phases[3] = {ps::Phase::trace, ps::Phase::accumulate, ps::Phase::sort};
      for (int i = 0; i < 3; ++i) {
        const double t = 1e9 * clock.seconds[static_cast<int>(phases[i])] / start.particles.size();
        best[vector][i] = r < 2 ? t : std::min(best[vector][i], t);
      }
      if (r < 2) {
        double crossings = 0;
        for (const int crossed : p.crossings) crossings += crossed;
        std::cout << ps::kernel_name() << ": " << crossings / p.particles.size() << " faces crossed per flight, "
                  << p.particles.size() << " left\n";
        result[vector] = p.particles.list();
      }
    }
    for (int v = 0; v < 2; ++v)
      std::cout << (v ? "vector" : "scalar") << " ns per particle: pass " << best[v][0] << ", deposit " << best[v][1]
                << ", sort " << best[v][2] << '\n';
    const bool same = result[0].size() == result[1].size() &&
                      std::memcmp(result[0].data(), result[1].data(), result[0].size() * sizeof(ps::Particle)) == 0;
    std::cout << (same ? "identical" : "DIFFERENT") << '\n';
  }
  PetscFinalize();
}
