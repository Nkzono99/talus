#include "talus/output.hpp"
#include "talus/parallel.hpp"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <numeric>
#include <set>
#include <thread>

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
  check(dense.iterations < 20 && streamed.iterations < 40, "iterations with the space outside", comm);
  if (!mesh.rank)
    std::cout << "PASS matrix_free_exterior max_field_error=" << error
              << " energy_error=" << energy_error << " residual=" << streamed.relative_residual
              << " iterations=" << dense.iterations << ',' << streamed.iterations
              << '\n';
}
void scatter_load(MPI_Comm comm) {
  // Periodic aliases, off-rank nodes, fixed boundaries and reduced floating
  // rows all use the same geometric load. Integer loads give an exact oracle
  // independent of PETSc's assembly/scatter implementation and reduction order.
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? make_slab(6, 0, 1, false) : RawMesh{};
  for (auto &face : raw.faces) if (face.second == 10) face.second = 12;
  auto mesh = distribute(std::move(raw), comm, {{1, 1, 0}, {12}});
  FieldOptions options;
  options.floating[12] = 0;
  Field field(mesh, 1, {}, options);
  std::vector<FaceLoad> cells(mesh.cells.size());
  std::vector<double> expected(mesh.global_nodes, 0);
  PetscInt begin, end;
  PS_PETSC(VecGetOwnershipRange(field.load, &begin, &end));
  std::size_t ghosts = 0;
  for (std::size_t ci = 0; ci < cells.size(); ++ci)
    for (int i = 0; i < 4; ++i) {
      const auto gid = mesh.cells[ci].gid[i];
      cells[ci][i] = 1 + 4 * (mesh.cells[ci].id % 17) + i;
      expected[gid] += cells[ci][i];
      ghosts += gid < begin || gid >= end;
    }
  MPI_Allreduce(MPI_IN_PLACE, expected.data(), mpi_count(expected.size()), MPI_DOUBLE, MPI_SUM, comm);
  check(mesh.size == 1 || global_sum(static_cast<double>(ghosts), comm) > 0,
        "scatter oracle exercises ghost contributions", comm);
  for (int pass = 0; pass < 3; ++pass) {
    if (pass == 2) field.refresh_mesh();
    field.clear_load();
    if (pass == 1)
      for (std::size_t ci = 0; ci < cells.size(); ++ci) field.add(mesh.cells[ci], cells[ci]);
    else {
      field.plasma_load = cells;
      field.tagged_load.clear();
      for (int c : mesh.tagged_cells) { // here only tagged_load counts
        field.tagged_load.push_back(cells[c]);
        field.plasma_load[c].fill(1000);
      }
      field.add_cell_loads();
    }
    field.assemble_load();
    // An assembly with no new additions must not deposit the old local load.
    field.assemble_load();
    const PetscScalar *values;
    PS_PETSC(VecGetArrayRead(field.load, &values));
    bool same = true;
    for (PetscInt gid = begin; gid < end; ++gid) same = same && values[gid - begin] == expected[gid];
    PS_PETSC(VecRestoreArrayRead(field.load, &values));
    check(same, "reverse scatter adds all shared/periodic nodal contributions exactly", comm);
    field.solve();
    check(field.relative_residual < 1e-8, "scatter load reaches floating/lifted solve", comm);
  }
  if (!mesh.rank) std::cout << "PASS reverse_scatter_load\n";
}
// The heavy secondaries stay where they were born. The light ones fly on, also to other ranks, and where the field
// pulls them back, they hit the wall again in the same step, where most are reflected at random.
enum class Secondaries { heavy, light, returning };
void emission_order(MPI_Comm comm, Secondaries kind) {
  auto mesh = distribute_slab(4, 0, 1, false, comm);
  Field field(mesh);
  for (auto &e : field.electric) e = {kind == Secondaries::returning ? 2. : 0., 0, 0};
  Physics model;
  Species primary;
  primary.name = "primary"; primary.ppc = 0; primary.density = 0;
  primary.macro_weight = .01;
  auto secondary = primary;
  secondary.name = "secondary"; secondary.mass = kind == Secondaries::heavy ? 1e6 : 1;
  model.species = {primary, secondary};
  SurfaceLaw law;
  law.yield_max = 1; law.yield_peak_energy = 2;
  law.secondary_temperature = .03; law.emitted_species = 1;
  if (kind != Secondaries::heavy) law.yield_max = 3; // several from one hit
  if (kind == Secondaries::returning) law.diffuse = .7;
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
  std::vector<std::uint32_t> backwards(reverse.particles.size());
  std::iota(backwards.rbegin(), backwards.rend(), 0);
  reverse.particles.arrange(backwards);
  forward.advance(field, .6, 1); forward.finish_step(field);
  double moved = 0; // away from the cells at the wall
  for (const auto &p : forward.particles)
    if (p.species == 1) {
      const auto &c = mesh.cells[p.cell];
      moved += std::none_of(c.boundary.begin(), c.boundary.end(), [](int tag) { return tag == 20; });
    }
  moved = global_sum(moved, comm);
  const double hits = global_sum(forward.dielectric_hits + forward.reflected, comm);
  const double primaries = 3 * global_sum(static_cast<double>(mesh.cells.size()), comm);
  check(kind == Secondaries::heavy ? moved == 0 : kind == Secondaries::light ? moved > 100 : hits > 1.5 * primaries,
        "what the secondaries do in their first step", comm);
  reverse.advance(field, .6, 1); reverse.finish_step(field);
  const auto by_id = [](const ParticleSet &p) {
    auto all = p.particles.list();
    std::sort(all.begin(), all.end(), [](const Particle &a, const Particle &b) { return a.id < b.id; });
    return all;
  };
  const auto first = by_id(forward), second = by_id(reverse);
  bool same = first.size() == second.size() && forward.birth_counter == reverse.birth_counter;
  std::uint64_t fingerprint = 0;
  for (std::size_t i = 0; same && i < first.size(); ++i) {
    const auto &a = first[i], &b = second[i];
    same = a.id == b.id && a.random_state == b.random_state && a.x == b.x && a.v == b.v &&
           a.species == b.species && a.cell == b.cell;
    fingerprint ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0] ^ a.random_state[1];
  }
  const double emitted = global_sum(forward.emitted, comm);
  check(same && emitted > 100,
        "secondary IDs/RNG/trajectories independent of input and migration arrival order", comm);
  bool named = true, apart = true;
  std::set<V3> velocities;
  for (std::size_t i = 0; i < first.size(); ++i) {
    const auto &p = first[i];
    named = named && (i == 0 || first[i - 1].id != p.id);
    if (p.species != 1) continue;
    named = named && p.id >> 32 == static_cast<std::uint64_t>(mesh.cells[p.cell].id) &&
            p.random_state == Random::particle(model.seed, p.id).state();
    apart = velocities.insert(p.v).second && apart;
  }
  check(named, "a secondary has an ID of the cell where it has come to rest, and the stream of this ID", comm);
  check(apart, "every secondary has a velocity of its own", comm);
  // Until it has come to rest, it has a number and a stream of its own too, also among those of one hit.
  double tried = 0;
  std::set<std::uint64_t> numbers;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face) {
      if (mesh.cells[ci].boundary[face] != 20) continue;
      auto rng = Random::particle(model.seed, 4 * ci + face);
      std::vector<Flight> born;
      forward.emit_electrons(static_cast<int>(ci), face, mesh.cells[ci].center(), .1, 1, forward.emission(1, .03), 5, rng, nullptr, born);
      for (const auto &p : born)
        apart = apart && (p.id & ParticleSet::provisional) && numbers.insert(p.id).second &&
                p.random_state == Random::particle(model.seed, p.id).state();
      ++tried;
    }
  check(apart && global_sum(tried, comm) > 10, "every secondary of a hit has a stream of its own", comm);
  MPI_Allreduce(MPI_IN_PLACE, &fingerprint, 1, MPI_UINT64_T, MPI_BXOR, comm);
  const auto count = forward.count();
  if (!mesh.rank)
    std::cout << "PASS secondary_birth_order kind=" << static_cast<int>(kind) << " count=" << count << " fingerprint=" << fingerprint << '\n';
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
  bool same = serial.born.size() == reversed.born.size() &&
              serial.birth_counter == reversed.birth_counter && serial.surface == reversed.surface &&
              serial.external_charge == reversed.external_charge && serial.external_energy == reversed.external_energy &&
              serial.emitted_energy == reversed.emitted_energy && serial.electrode_charge == reversed.electrode_charge &&
              serial.injected == reversed.injected && serial.emitted == reversed.emitted;
  std::uint64_t fingerprint = 0;
  for (std::size_t i = 0; same && i < serial.born.size(); ++i) {
    const auto &a = serial.born[i], &b = reversed.born[i];
    same = a.id == b.id && a.random_state == b.random_state && a.x == b.x && a.v == b.v &&
           a.species == b.species && a.cell == b.cell && a.remaining == b.remaining &&
           a.end_kick == b.end_kick && a.segment_electric == b.segment_electric;
    fingerprint ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0] ^ a.random_state[1];
  }
  const auto count = serial.count();
  check(same && count > 1000, "source births/IDs/ledgers independent of threads and face traversal", comm);
  // In this fixture inflow is at z=1 and emission at z=0. Reconstruct scalar
  // charge ledgers from the canonical birth stream, independently of source
  // finalization; parallel workers must not change the addition order.
  ChargeSum external, electrode;
  for (const auto &p : serial.born) {
    if (p.x[2] > .5) external += serial.charge(p) * p.weight;
    else electrode += -serial.charge(p) * p.weight;
  }
  check(serial.external_charge == external && serial.electrode_charge == electrode,
        "source scalar charge ledgers follow the canonical birth stream", comm);
  MPI_Allreduce(MPI_IN_PLACE, &fingerprint, 1, MPI_UINT64_T, MPI_BXOR, comm);
  if (!mesh.rank)
    std::cout << "PASS source_birth_order count=" << count << " fingerprint=" << fingerprint << '\n';
}
void particle_passes(MPI_Comm comm) {
  auto mesh = distribute_slab(6, 0, 1, false, comm, {{1, 1, 0}});
  Field a(mesh), b(mesh);
  ParticleSet reference(mesh), fused(mesh);
  reference.initialize(8, 1, 25, .2, 714);
  fused.initialize(8, 1, 25, .2, 714);
  const auto unequal = [](Particle &p) { p.weight *= 1 + .125 * (p.id % 7); };
  reference.particles.modify(unequal);
  fused.particles.modify(unequal);
  reference.physics.magnetic = fused.physics.magnetic = {.2, -.1, .3};
  const double dt = .017;
  for (auto &e : a.electric) e = {.1, .2, -.3};
  b.electric = a.electric;
#ifdef _OPENMP
  const int threads = thread_count();
  omp_set_num_threads(1);
#endif
  // Both half kicks on their own; includes cross-cell/rank trajectories.
  reference.kick(a, .5 * dt);
  reference.drift(dt);
  std::vector<double> serial_moments, threaded_moments;
  reference.deposit(a, &serial_moments);
  a.solve();
  reference.kick(a, .5 * dt);
  const auto serial = reference.finish_step(a);
#ifdef _OPENMP
  omp_set_num_threads(threads);
#endif
  fused.advance(b, dt, 1);
  fused.deposit(b, &threaded_moments);
  b.solve();
  const auto totals = fused.finish_step(b);
  bool same = serial_moments == threaded_moments && a.plasma_load == b.plasma_load &&
              reference.particles.size() == fused.particles.size() && serial == totals;
  for (std::size_t i = 0; same && i < reference.particles.size(); ++i) {
    const auto &p = reference.particles[i], &q = fused.particles[i];
    same = p.id == q.id && p.x == q.x && p.v == q.v && p.cell == q.cell && p.random_state == q.random_state;
  }
  check(same, "stable index, routing, moments and fused kicks are thread independent", comm);
  Field c(mesh);
  for (auto &e : c.electric) e = {.1, .2, -.3};
  ParticleSet joint(mesh);
  joint.initialize(8, 1, 25, .2, 714);
  joint.particles.modify(unequal);
  joint.physics.magnetic = reference.physics.magnetic;
  std::vector<double> joint_moments;
  joint.advance_and_deposit(c, dt, 1, &joint_moments);
  check(joint_moments == serial_moments && c.plasma_load == b.plasma_load, "deposition during the drift", comm);
  const double charge = fused.plasma_charge(), energy = fused.kinetic_energy();
  check(std::abs(totals[0] - charge) < 1e-12 &&
            std::abs(totals[1] - energy) < 1e-12 * std::max(1., energy),
        "fused final charge/kinetic diagnostics match independent particle sums", comm);
  if (!mesh.rank) std::cout << "PASS fused_particle_passes\n";
}
// Which cells get the time that the sources, the flights and the hits take, for the load balance.
void cell_times(MPI_Comm comm) {
  auto mesh = distribute_slab(6, 0, 1, false, comm);
  Field field(mesh);
  Physics model;
  Species electron;
  electron.name = "electron"; electron.ppc = 0; electron.macro_weight = 1e-4;
  electron.inflow_tags = {11}; electron.drift = {0, 0, -.7};
  model.species = {electron};
  ParticleSet p(mesh);
  p.configure(model);
  const auto count = mesh.cells.size();
  std::vector<int> births(count), top(count), bottom(count);
  std::vector<double> height(count);
  const auto occupied = [&](std::size_t c) { return height[c] > .3 && height[c] < .6; };
  for (std::size_t c = 0; c < count; ++c) {
    const auto &cell = mesh.cells[c];
    for (const int tag : cell.boundary) {
      if (tag == 11) top[c] = 1;
      if (tag == 10) bottom[c] = 1;
    }
    height[c] = cell.center()[2];
    if (occupied(c))
      for (int i = 0; i < 400; ++i)
        p.particles.push_back(p.create_particle(static_cast<int>(c), 0, cell.center(), {}, .01));
  }
  const auto booked = [&](const std::function<bool(std::size_t, double)> &right) {
    bool all = p.cell_seconds.size() == count;
    for (std::size_t c = 0; all && c < count; ++c) all = right(c, p.cell_seconds[c]);
    return all;
  };
  // What the cells get lies in the phases that count as work, not in the waiting for a rank that comes 20 ms late.
  phase_clock().start();
  const auto only_work = [&](int late, const std::function<void()> &step) {
    p.cell_seconds.assign(count, 0.);
    if (mesh.rank == late) std::this_thread::sleep_for(std::chrono::milliseconds(20));
    const double before = phase_clock().work();
    step();
    return std::accumulate(p.cell_seconds.begin(), p.cell_seconds.end(), 0.) < phase_clock().work() - before + 1e-5;
  };
  p.inject_sources(field, .1, 1);
  check(p.cell_seconds.empty(), "cells are timed although nobody wants to know", comm);
  p.born.clear();
  bool work = only_work(0, [&]() {
    const PhaseScope scope(Phase::sources);
    p.inject_sources(field, .1, 2);
  });
  for (const auto &birth : p.born) ++births[birth.cell];
  std::array<double, 2> rate{1e9, 0}; // the least and the most time for a face or half a birth
  for (std::size_t c = 0; c < count; ++c)
    if (top[c]) {
      const double share = p.cell_seconds.at(c) / (1 + 2 * births[c]);
      rate = {std::min(rate[0], share), std::max(rate[1], share)};
    }
  check(booked([&](std::size_t c, double seconds) { return (seconds > 0) == (top[c] == 1); }) &&
            rate[1] < 1.001 * rate[0] + 1e-15 && work,
        "time of the sources by cell", comm);
  check(global_sum(static_cast<double>(p.born.size()), comm) > 100, "no births to time", comm);
  // The others stay where they are, and the births do not get to the cells below.
  work = only_work(0, [&]() { p.drift(.1); });
  check(booked([&](std::size_t c, double seconds) { return births[c] ? seconds > 0 : seconds == 0 || height[c] > .3; }) && work,
        "time of the births by cell", comm);
  double seconds = 0;
  int residents = 0;
  for (std::size_t c = 0; c < count; ++c)
    if (occupied(c)) {
      seconds += p.cell_seconds[c];
      ++residents;
    }
  check((seconds > 0) == (residents > 0), "time of the flights by cell", comm);
  // Everything falls to the bottom. Only hits happen in the cells there.
  for (int late = 0; late < mesh.size; ++late) {
    const auto hits = p.electrode_hits;
    for (std::size_t c = 0; c < count; ++c)
      if (occupied(c)) p.particles.push_back(p.create_particle(static_cast<int>(c), 0, mesh.cells[c].center(), {}, .01));
    p.particles.modify([](Particle &a) { a.v = {0, 0, -20}; });
    work = only_work(late, [&]() { p.drift(.1); });
    seconds = 0;
    for (std::size_t c = 0; c < count; ++c) seconds += bottom[c] * p.cell_seconds[c];
    const auto fallen = p.electrode_hits - hits;
    check((seconds > 0 || !fallen) && work, "time of the hits by cell", comm);
    check(global_sum(static_cast<double>(fallen), comm) > 100, "no hits to time", comm);
  }
  phase_clock().stop();
  phase_clock().seconds.fill(0);
  if (!mesh.rank) std::cout << "PASS cell_times\n";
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
  scatter_load(comm);
  for (const auto kind : {Secondaries::heavy, Secondaries::light, Secondaries::returning}) emission_order(comm, kind);
  source_order(comm);
  particle_passes(comm);
  cell_times(comm);
  if (!rank)
    std::cout << "HYBRID VERIFICATIONS PASSED threads=" << active << '\n';
}
} // namespace ps
