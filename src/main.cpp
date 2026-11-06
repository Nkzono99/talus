#include "plasmasim/balance.hpp"
#include "plasmasim/output.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace {
int int_option(const char *name, int value) {
  PetscInt x = value;
  PS_PETSC(PetscOptionsGetInt(nullptr, nullptr, name, &x, nullptr));
  ps::require(x >= std::numeric_limits<int>::min() && x <= std::numeric_limits<int>::max(),
              "Integer option out of range");
  return static_cast<int>(x);
}
double real_option(const char *name, double x) {
  PS_PETSC(PetscOptionsGetReal(nullptr, nullptr, name, &x, nullptr));
  ps::require(std::isfinite(x), std::string("Nonfinite option ") + name);
  return x;
}
std::string string_option(const char *name, const std::string &value) {
  char text[4096];
  PetscBool set = PETSC_FALSE;
  PS_PETSC(PetscOptionsGetString(nullptr, nullptr, name, text, sizeof(text), &set));
  return set ? text : value;
}
bool flag(const char *name, bool default_value = false) {
  PetscBool value = default_value ? PETSC_TRUE : PETSC_FALSE;
  PS_PETSC(PetscOptionsGetBool(nullptr, nullptr, name, &value, nullptr));
  return value;
}
} // namespace
int main(int argc, char **argv) {
  const char help[] =
      "plasmasim: 3D electrostatic tetrahedral PIC with dielectric charging.\n"
      "-verify : numerical/MPI verification suite\n"
      "-mesh FILE : Gmsh 2.2 ASCII; otherwise generate a slab\n"
      "-n 8 -surface_amplitude 0.06 -grading 1.5 : generated slab mesh\n"
      "-write_mesh FILE -mesh_only : export generated/input mesh and exit\n"
      "-steps 20 -dt 0.005 -ppc 8 -density 1 -epsilon 4\n"
      "-ion_mass 1836 -ion_temperature 0.1 -seed 42\n"
      "-voltage_bottom 0 -voltage_top 0 -output runs/demo -output_every 0\n"
      "-balance_initial true -balance_every 20 -balance_threshold 1.15\n"
      "-balance_cell_weight 4 -balance_particle_weight 1 -balance_min_improvement 0.05\n"
      "-options_file cases/dielectric.opts : load a PETSc options file\n"
      "All physical input/output uses normalized units; see docs/design.md.\n";
  if (PetscInitialize(&argc, &argv, nullptr, help))
    return 1;
  int rank = 0;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  try {
    PetscBool helping = PETSC_FALSE;
    PS_PETSC(PetscOptionsHasName(nullptr, nullptr, "-help", &helping));
    if (helping) {
      PetscFinalize();
      return 0;
    }
    if (flag("-verify")) {
      ps::verify(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    const int n = int_option("-n", 8), steps = int_option("-steps", 20),
              ppc = int_option("-ppc", 8), every = int_option("-output_every", 0),
              seed = int_option("-seed", 42);
    const double dt = real_option("-dt", .005), eps = real_option("-epsilon", 4),
                 amplitude = real_option("-surface_amplitude", .06),
                 grading = real_option("-grading", 1.5);
    const double density = real_option("-density", 1), mi = real_option("-ion_mass", 1836),
                 ti = real_option("-ion_temperature", .1);
    const double bottom = real_option("-voltage_bottom", 0), top = real_option("-voltage_top", 0);
    const std::string input = string_option("-mesh", ""),
                      output = string_option("-output", "runs/demo"),
                      meshout = string_option("-write_mesh", "");
    ps::require(steps >= 0 && every >= 0 && seed >= 0 && dt > 0 && !output.empty(),
                "Invalid run options");
    ps::BalanceOptions balance;
    balance.initial = flag("-balance_initial", true);
    balance.every = int_option("-balance_every", balance.every);
    balance.cell_weight = real_option("-balance_cell_weight", balance.cell_weight);
    balance.particle_weight = real_option("-balance_particle_weight", balance.particle_weight);
    balance.threshold = real_option("-balance_threshold", balance.threshold);
    balance.min_improvement = real_option("-balance_min_improvement", balance.min_improvement);
    balance.validate();
    double start = MPI_Wtime();
    ps::RawMesh raw;
    if (rank == 0) {
      raw = input.empty() ? ps::make_slab(n, amplitude, grading) : ps::read_gmsh(input);
      if (!meshout.empty())
        ps::write_gmsh(raw, meshout);
    }
    if (flag("-mesh_only")) {
      MPI_Barrier(PETSC_COMM_WORLD);
      PetscFinalize();
      return 0;
    }
    {
      auto mesh = ps::distribute(std::move(raw), PETSC_COMM_WORLD);
      const double mesh_seconds = ps::global_max(MPI_Wtime() - start, mesh.comm);
      start = MPI_Wtime();
      ps::Field field(mesh, eps, [bottom, top](const ps::Node &node) {
        return node.boundary == 10 ? bottom : top;
      });
      ps::ParticleSet particles(mesh);
      particles.initialize(ppc, density, mi, ti, static_cast<std::uint64_t>(seed));
      const double q0 = particles.plasma_charge();
      ps::BalanceResult initial_balance;
      if (balance.initial)
        initial_balance = ps::rebalance(mesh, particles, field, balance, true);
      else
        initial_balance.before = initial_balance.after = ps::load_stats(mesh, particles, balance);
      particles.deposit(field);
      field.solve();
      const double setup_seconds = ps::global_max(MPI_Wtime() - start, mesh.comm);
      if (rank == 0)
        std::filesystem::create_directories(output);
      std::ofstream diagnostic, balance_log;
      std::uint64_t rebalances = initial_balance.changed ? 1 : 0;
      std::uint64_t moved_cells = initial_balance.moved_cells,
                    moved_particles = initial_balance.moved_particles;
      const auto log_balance = [&](int step, const ps::BalanceResult &result) {
        if (rank == 0) {
          balance_log << step << ',' << result.changed << ',' << result.before.work_imbalance << ','
                      << result.after.work_imbalance << ',' << result.before.particle_imbalance
                      << ',' << result.after.particle_imbalance << ',' << result.moved_cells << ','
                      << result.moved_particles << ',' << result.seconds << '\n';
          ps::require(bool(balance_log), "Load balance log write failed");
        }
      };
      if (rank == 0) {
        std::ofstream config(output + "/run_config.txt");
        ps::require(bool(config), "Cannot write run configuration");
        config << std::setprecision(17) << "input_mesh=" << input << "\nn=" << n
               << "\namplitude=" << amplitude << "\ngrading=" << grading << "\nsteps=" << steps
               << "\ndt=" << dt << "\nppc=" << ppc << "\ndensity=" << density << "\nepsilon=" << eps
               << "\nion_mass=" << mi << "\nion_temperature=" << ti << "\nseed=" << seed
               << "\nvoltage_bottom=" << bottom << "\nvoltage_top=" << top
               << "\nranks=" << mesh.size << "\nbalance_initial=" << balance.initial
               << "\nbalance_every=" << balance.every
               << "\nbalance_cell_weight=" << balance.cell_weight
               << "\nbalance_particle_weight=" << balance.particle_weight
               << "\nbalance_threshold=" << balance.threshold
               << "\nbalance_min_improvement=" << balance.min_improvement << '\n';
        config.close();
        ps::require(bool(config), "Run configuration write failed");
        diagnostic.open(output + "/diagnostics.csv");
        ps::require(bool(diagnostic), "Cannot write diagnostics");
        diagnostic << std::setprecision(17);
        diagnostic << "step,time,particles,q_plasma,q_surface,q_electrode,charge_defect,kinetic_"
                      "energy,field_energy,absorbed_kinetic_energy,ksp_iterations,poisson_relative_"
                      "residual,solve_seconds,drift_seconds\n";
        balance_log.open(output + "/load_balance.csv");
        ps::require(bool(balance_log), "Cannot write load balance log");
        balance_log << std::setprecision(17)
                    << "step,changed,work_before,work_after,particles_before,particles_after,"
                       "moved_cells,moved_particles,seconds\n";
        std::cout << "mesh: " << mesh.global_cells << " cells, " << mesh.global_nodes << " nodes, "
                  << mesh.size << " ranks; h_min=" << mesh.hmin << '\n';
        std::cout << "mesh_seconds=" << mesh_seconds << " setup_seconds=" << setup_seconds << '\n';
        if (dt * std::sqrt(density) > .2)
          std::cout << "Numerical resolution note: dt * omega_pe > 0.2; run a timestep convergence "
                       "study.\n";
      }
      log_balance(0, initial_balance);
      double total_solve = 0, total_drift = 0, total_balance = 0, total_advance = 0;
      for (int step = 0; step <= steps; ++step) {
        double solve_time = 0, drift_time = 0;
        if (step > 0) {
          const double advance_start = MPI_Wtime();
          particles.kick(field, .5 * dt);
          start = MPI_Wtime();
          particles.drift(dt);
          drift_time = ps::global_max(MPI_Wtime() - start, mesh.comm);
          start = MPI_Wtime();
          particles.deposit(field);
          field.solve();
          solve_time = ps::global_max(MPI_Wtime() - start, mesh.comm);
          particles.kick(field, .5 * dt);
          total_solve += solve_time;
          total_drift += drift_time;
          if (balance.every > 0 && step % balance.every == 0 && step < steps) {
            const auto result = ps::rebalance(mesh, particles, field, balance);
            total_balance += result.seconds;
            rebalances += result.changed ? 1 : 0;
            moved_cells += result.moved_cells;
            moved_particles += result.moved_particles;
            log_balance(step, result);
          }
          total_advance += ps::global_max(MPI_Wtime() - advance_start, mesh.comm);
        }
        const double qp = particles.plasma_charge(), qs = particles.surface_charge(),
                     qe = ps::global_sum(particles.electrode_charge, mesh.comm);
        const double defect = qp + qs + qe - q0, kinetic = particles.kinetic_energy(),
                     energy = field.energy(),
                     absorbed = ps::global_sum(particles.absorbed_energy, mesh.comm);
        const auto count = particles.count();
        ps::require(std::abs(defect) < 1e-10 * std::max(1., density),
                    "Particle/surface/electrode charge balance failed");
        ps::require(std::abs(field.load_sum() - qp - qs) < 1e-10 * std::max(1., density),
                    "Deposited charge mismatch");
        if (rank == 0) {
          diagnostic << step << ',' << step * dt << ',' << count << ',' << qp << ',' << qs << ','
                     << qe << ',' << defect << ',' << kinetic << ',' << energy << ',' << absorbed
                     << ',' << field.iterations << ',' << field.relative_residual << ','
                     << solve_time << ',' << drift_time << '\n';
          ps::require(bool(diagnostic), "Diagnostics write failed");
        }
        if (step == steps || (every > 0 && step % every == 0))
          ps::write_output(mesh, field, particles, output, step);
      }
      const double max_cells = ps::global_max(static_cast<double>(mesh.cells.size()), mesh.comm);
      const double max_nodes = ps::global_max(static_cast<double>(mesh.nodes.size()), mesh.comm);
      const double max_particles =
          ps::global_max(static_cast<double>(particles.particles.size()), mesh.comm);
      const auto final_load = ps::load_stats(mesh, particles, balance);
      std::uint64_t local[3] = {particles.dielectric_hits, particles.electrode_hits,
                                particles.migrations},
                    all[3]{};
      MPI_Allreduce(local, all, 3, MPI_UINT64_T, MPI_SUM, mesh.comm);
      if (rank == 0) {
        std::ofstream summary(output + "/summary.txt");
        ps::require(bool(summary), "Cannot write summary");
        summary << std::setprecision(17);
        summary << "ranks=" << mesh.size << "\ncells=" << mesh.global_cells
                << "\nnodes=" << mesh.global_nodes << "\nmax_local_cells=" << max_cells
                << "\nmax_local_nodes=" << max_nodes << "\nmax_local_particles=" << max_particles
                << "\nmesh_seconds=" << mesh_seconds << "\nsetup_seconds=" << setup_seconds
                << "\nsolve_seconds=" << total_solve << "\ndrift_seconds=" << total_drift
                << "\nadvance_seconds=" << total_advance
                << "\ninitial_balance_seconds=" << initial_balance.seconds
                << "\nbalance_seconds=" << total_balance << "\nrebalances=" << rebalances
                << "\nbalance_moved_cells=" << moved_cells
                << "\nbalance_moved_particles=" << moved_particles
                << "\ninitial_work_imbalance_before=" << initial_balance.before.work_imbalance
                << "\ninitial_work_imbalance_after=" << initial_balance.after.work_imbalance
                << "\ninitial_particle_imbalance_before="
                << initial_balance.before.particle_imbalance
                << "\ninitial_particle_imbalance_after=" << initial_balance.after.particle_imbalance
                << "\nfinal_work_imbalance=" << final_load.work_imbalance
                << "\nfinal_particle_imbalance=" << final_load.particle_imbalance
                << "\ndielectric_hits=" << all[0] << "\nelectrode_hits=" << all[1]
                << "\nmigrations=" << all[2] << '\n';
        summary.close();
        ps::require(bool(summary), "Summary write failed");
        std::cout << "completed " << steps << " steps; dielectric_hits=" << all[0]
                  << " electrode_hits=" << all[1] << " migrations=" << all[2]
                  << " rebalances=" << rebalances << " work_imbalance=" << final_load.work_imbalance
                  << "; output=" << output << '\n';
      }
    }
    PetscFinalize();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "plasmasim rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(PETSC_COMM_WORLD, 1);
    return 1;
  }
}
