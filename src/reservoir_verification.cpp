#include "talus/output.hpp"
#include "talus/state_io.hpp"
#include <algorithm>

namespace ps {
void verify_reservoirs(MPI_Comm comm, const std::string &directory) {
  static_assert(ParticleStore::bytes == 96, "Reservoir state must not enlarge the particles");
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{};
  if (rank == 0)
    for (auto &face : raw.faces) if (face.second == 11) face.second = 77;
  MeshOptions options;
  options.periodic = {1, 1, 0};
  options.reservoir_tags = {77};
  auto mesh = distribute(std::move(raw), comm, options);
  FieldOptions fo;
  fo.reservoir_tags = {77};
  fo.reservoir_potential[77] = .7;
  Field field(mesh, 1, [](const Node &) { return .2; }, fo);
  field.clear_load();
  field.assemble_load();
  field.solve();
  double error = 0;
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    error = finite_max(error, std::abs(field.potential[i] - (.2 + .5 * mesh.nodes[i].x[2])));
  require(global_max(error, comm) < 1e-10, "Reservoir Dirichlet manufactured solution failed");
  PS_PETSC(PetscPrintf(comm, "PASS reservoir_potential custom_tag=77 error=%.12g\n", global_max(error, comm)));

  Physics model;
  Species s;
  s.name = "beam";
  s.density = 0;
  s.ppc = 8;
  s.macro_weight = .00125;
  s.drift = {9, 8, 7};
  s.inflow_density = 4;
  s.inflow_temperature = V3{};
  s.inflow_drift = V3{0, 0, -2};
  s.inflow_tags = {77};
  model.species = {s};
  ParticleSet particles(mesh);
  particles.initialize(model);
  require(particles.count() == 0, "Inflow density changed initial loading");
  // Zero electric field isolates birth distribution from the half kick.
  std::fill(field.electric.begin(), field.electric.end(), V3{});
  particles.inject_sources(field, .05, 1);
  int wrong = 0;
  for (const auto &p : particles.born)
    wrong |= p.v != V3{0, 0, -2} || p.weight != s.macro_weight;
  MPI_Allreduce(MPI_IN_PLACE, &wrong, 1, MPI_INT, MPI_MAX, comm);
  require(!wrong && particles.count() == 320, "Separate inflow density/drift/temperature failed");
  PS_PETSC(PetscPrintf(comm, "PASS separate_inflow births=%llu\n", (unsigned long long)particles.count()));

  s.density = 0;
  s.ppc = 0;
  s.inflow_density = 1;
  s.inflow_target_density = 1;
  model.species = {s};
  Reservoir r;
  r.density_matched = true;
  r.layer_width = .5;
  r.tau = 1;
  r.potential = .7;
  model.reservoirs[77] = r;
  ParticleSet controlled(mesh);
  controlled.initialize(model);
  const auto &layer = controlled.reservoir_layers.at(77);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    if (layer.contains(c))
      controlled.particles.push_back(controlled.create_particle(ci, 0, c.center(), {}, .5 * c.volume));
  }
  controlled.update_reservoirs(.01);
  auto &state = controlled.reservoir_feedback.at({77, 0});
  require(std::abs(state.measured_density - .5) < 1e-14 && std::abs(state.log_scale - .005) < 1e-14,
          "Reservoir integral response to half target density failed");
  state.log_scale = std::log(r.max_scale);
  controlled.update_reservoirs(.01);
  require(state.log_scale == std::log(r.max_scale), "Reservoir anti-windup failed");
  for (std::size_t i = 0; i < controlled.particles.size(); ++i) controlled.particles.weight[i] *= 4;
  controlled.update_reservoirs(.01);
  require(std::abs(state.log_scale - (std::log(r.max_scale) - .01)) < 1e-14,
          "Reservoir did not leave saturation after overshoot");
  controlled.deposit(field);
  field.solve();
  RunState run;
  run.step = 3;
  run.dt = .01;
  run.bottom = .2;
  run.physics = controlled.physics;
  run.field = fo;
  run.initial_charge = controlled.plasma_charge();
  const auto path = directory + "/reservoir.h5";
  write_state(mesh, field, controlled, run, path);
  const auto saved = read_run_state(path, comm);
  auto restored_mesh = read_mesh_state(path, comm);
  Field restored_field(restored_mesh, 1, [](const Node &) { return .2; }, saved.field);
  ParticleSet restored(restored_mesh);
  restored.configure(saved.physics);
  restore_state(path, restored, restored_field);
  const auto &restored_state = restored.reservoir_feedback.at({77, 0});
  require(restored_state.log_scale == state.log_scale &&
              restored_state.measured_density == state.measured_density &&
              restored_state.updates == state.updates, "Reservoir checkpoint state differs");
  restored.update_reservoirs(.01);
  controlled.update_reservoirs(.01);
  require(restored_state.log_scale == state.log_scale && restored_state.measured_density == state.measured_density,
          "Reservoir checkpoint continuation differs");
  PS_PETSC(PetscPrintf(comm, "PASS reservoir_feedback density=%.12g log_scale=%.12g updates=%llu\n",
                      state.measured_density, state.log_scale, (unsigned long long)state.updates));
}
} // namespace ps
