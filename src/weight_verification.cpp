#include "talus/particles.hpp"
#include "talus/state_io.hpp"
#include "talus/weight_sum.hpp"
#include <algorithm>
#include <cstring>
#include <numeric>
#include <set>

namespace ps {
namespace {
using Moments = std::array<long double, 14>;
Moments moments(const ParticleSet &p, int cell = -1) {
  Moments m{};
  for (const auto &a : p.particles) {
    if (cell >= 0 && a.cell != cell)
      continue;
    m[0] += a.weight;
    m[1] += p.charge(a) * a.weight;
    for (int d = 0; d < 3; ++d) {
      m[2 + d] += static_cast<long double>(a.weight) * a.x[d];
      m[5 + d] += static_cast<long double>(a.weight) * a.v[d];
      m[8 + d] += static_cast<long double>(a.weight) * a.v[d] * a.v[d];
      m[11 + d] += static_cast<long double>(a.weight) * std::pow(a.v[d], 4);
    }
  }
  if (cell < 0)
    MPI_Allreduce(MPI_IN_PLACE, m.data(), m.size(), MPI_LONG_DOUBLE, MPI_SUM, p.mesh.comm);
  return m;
}
void conserved(const Moments &a, const Moments &b, bool center = true) {
  for (int k = 0; k < 11; ++k) {
    if (!center && k >= 2 && k < 5)
      continue;
    require(std::abs(a[k] - b[k]) < 3e-13L * std::max(1.L, std::abs(a[k])),
            "Split/merge weight, charge, center, momentum or diagonal energy not conserved");
  }
}
std::uint64_t fingerprint(const ParticleSet &p) {
  std::uint64_t value = 0;
  for (const auto &a : p.particles) {
    std::uint64_t h = 1469598103934665603ULL;
    const auto add = [&](const auto &x) {
      const auto *b = reinterpret_cast<const unsigned char *>(&x);
      for (std::size_t i = 0; i < sizeof x; ++i) {
        h ^= b[i];
        h *= 1099511628211ULL;
      }
    };
    add(a.id);
    add(a.random_state);
    add(a.x);
    add(a.v);
    add(a.weight);
    value ^= h;
  }
  MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_UINT64_T, MPI_BXOR, p.mesh.comm);
  return value;
}
void reverse(ParticleStore &particles) {
  std::vector<std::uint32_t> order(particles.size());
  std::iota(order.rbegin(), order.rend(), 0);
  particles.arrange(order);
}
} // namespace
void verify_weights(MPI_Comm comm, const std::string &directory) {
  static_assert(ParticleStore::bytes == 96);
  auto mesh = distribute_slab(2, 0, 1, false, comm);
  Field f(mesh, 1, [](const Node &n) { return .3 + .7 * n.x[2]; });
  f.assemble_load();
  f.solve();
  Physics model;
  Species s;
  s.name = "test";
  s.ppc = 0;
  model.species = {s};
  model.weights.mode = "split";
  model.weights.target_ppc = 8;
  ParticleSet p(mesh);
  p.configure(model);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    auto a = p.create_particle(ci, 0, c.center(), {.3, -.4, .7}, c.volume * .83);
    a.end_kick = .007;
    p.particles.push_back(a);
  }
  std::vector<Moments> local_before;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    local_before.push_back(moments(p, ci));
  const auto before = moments(p);
  p.control_weights(f, 0, 1);
  conserved(before, moments(p));
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    conserved(local_before[ci], moments(p, ci));
  std::set<std::uint64_t> ids;
  bool jittered = false;
  for (const auto &a : p.particles) {
    require(ids.insert(a.id).second, "Duplicate split particle ID");
    require(a.end_kick == .007,
            "Split children lost the unfinished source/surface kick");
    const auto b = mesh.cells[a.cell].barycentric(a.x);
    for (double x : b)
      require(x >= -1e-14, "Split child left its tetrahedron");
    jittered = jittered || a.x != mesh.cells[a.cell].center();
    require(a.random_state == Random::particle(p.physics.seed, a.id).state(),
            "Child RNG does not follow new ID");
  }
  require(jittered, "Split children did not separate");
  require(std::abs(global_sum(p.weight_potential_change, comm)) < 1e-13,
          "Split changed linear potential energy");
  PS_PETSC(PetscPrintf(comm, "PASS weight_split count=%llu fingerprint=%llu du=%.12g\n",
                       (unsigned long long)p.count(), (unsigned long long)fingerprint(p),
                       global_sum(p.weight_potential_change, comm)));
  // Exactly one unequal-weight merge per cell, tested independently of every
  // other cell so cancellation cannot hide a conservation error.
  ParticleSet single(mesh);
  single.configure(model);
  single.physics.weights.mode = "split_merge";
  single.physics.weights.target_ppc = 1;
  single.physics.weights.max_ppc = 4;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int j = 0; j < 5; ++j) {
      const auto &c = mesh.cells[ci];
      const auto x = .8 * c.center() + .2 * c.x[j % 4];
      single.particles.push_back(single.create_particle(
          ci, 0, x, {.1 + .04 * j, .5 - .06 * j, -.2 - .03 * j}, c.volume * (j + 1) / 15));
    }
  local_before.clear();
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    local_before.push_back(moments(single, ci));
  single.electrode_charge = .125;
  single.floating_charge[123] = .25;
  single.control_weights(f, 0, 1);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    conserved(local_before[ci], moments(single, ci));
  require(single.weight_merges == mesh.cells.size() &&
              single.particles.size() == 2 * mesh.cells.size(),
          "Single-merge conservation fixture did not merge");
  require(single.electrode_charge == .125 && single.floating_charge.at(123) == .25,
          "Resampling changed boundary charge ledger");
  // Three equal weights fit into two of the largest weight up to 2/3 of it. This is twice the target weight for
  // the first species and the weight at birth for the second. Just below, one group of three in each cell becomes
  // two; just above, nothing happens.
  double birth = 1e300;
  for (const auto &c : mesh.cells) birth = std::min(birth, c.volume);
  birth = -global_max(-birth, comm);
  for (const int species : {0, 1}) for (const bool fits : {true, false}) {
    ParticleSet equal(mesh);
    auto pair = single.physics;
    pair.species.push_back(pair.species[0]);
    pair.species[1].name = "other";
    equal.configure(pair);
    equal.physics.species[0].macro_weight = 1e3;
    equal.physics.species[1].macro_weight = birth;
    for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
      for (int j = 0; j < 5; ++j)
        equal.particles.push_back(equal.create_particle(ci, species, mesh.cells[ci].center(), {.1 + .04 * j, .5 - .06 * j, -.2 - .03 * j},
                                                        (species ? birth : 2 * mesh.cells[ci].volume) * (fits ? .665 : .67)));
    equal.control_weights(f, 0, 1);
    require(equal.weight_splits == 0 && equal.weight_merges == (fits ? mesh.cells.size() : 0) &&
                equal.particles.size() == (fits ? 4 : 5) * mesh.cells.size(),
            "The largest weight decides wrongly which particles merge");
  }
  PS_PETSC(PetscPrintf(comm, "PASS per_operation_weight_conservation\n"));
  // A sparse selection must leave every outside particle in drift order and
  // make the same selected-cell birth decisions after an arbitrary permutation.
  ParticleSet masked(mesh), permuted(mesh);
  masked.configure(model);
  masked.physics.weights.every = 2;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    masked.weight_selected[ci] = mesh.cells[ci].id % 2 == 0;
    for (int j = 0; j < 3; ++j)
      masked.particles.push_back(masked.create_particle(
          ci, 0, mesh.cells[ci].center(), {.2, -.1, .3}, mesh.cells[ci].volume * .83));
  }
  reverse(masked.particles);
  const auto original = masked.particles;
  permuted.configure(masked.physics);
  permuted.weight_selected = masked.weight_selected;
  permuted.particles = masked.particles;
  permuted.birth_counter = masked.birth_counter;
  reverse(permuted.particles);
  masked.control_weights(f, 0, 2);
  permuted.control_weights(f, 0, 2);
  require(fingerprint(masked) == fingerprint(permuted) &&
              masked.birth_counter == permuted.birth_counter,
          "Selected-cell control depends on input particle order");
  std::size_t outside = 0;
  for (const auto &a : original)
    if (!masked.weight_selected[a.cell]) {
      require(outside < masked.particles.size(), "Weight control lost an unselected particle");
      const auto b = masked.particles[outside++];
      require(a.id == b.id && a.random_state == b.random_state && a.cell == b.cell &&
                  a.x == b.x && a.v == b.v && a.weight == b.weight && a.end_kick == b.end_kick,
              "Weight control changed an unselected particle or its drift order");
    }
  const auto held = fingerprint(masked);
  masked.control_weights(f, 0, 3);
  require(fingerprint(masked) == held && masked.weight_control_seconds == 0,
          "Skipped weight-control step changed particles or retained timing");
  PS_PETSC(PetscPrintf(comm, "PASS selected_cell_order_and_skipped_control\n"));
  // Many independent Maxwellian velocity groups with unequal weights.
  p.particles.clear();
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    auto rng = Random::initial(42, mesh.cells[ci].id, 9);
    for (int j = 0; j < 1024; ++j) {
      auto v = maxwell_velocity(s, rng);
      p.particles.push_back(p.create_particle(ci, 0, mesh.cells[ci].center(), v,
                                              mesh.cells[ci].volume * (.5 + rng.uniform()) / 1024));
    }
  }
  const auto initial = moments(p);
  // First merge really combines different velocities, not just duplicate siblings.
  p.physics.weights.mode = "split_merge";
  p.physics.weights.target_ppc = 512;
  p.physics.weights.max_ppc = 512;
  p.control_weights(f, 0, 2);
  conserved(initial, moments(p));
  for (int cycle = 0; cycle < 100; ++cycle) {
    p.physics.weights.mode = "split";
    p.physics.weights.target_ppc = 2048;
    auto prev = moments(p);
    p.control_weights(f, 0, 3 + 2 * cycle);
    conserved(prev, moments(p));
    p.physics.weights.mode = "split_merge";
    p.physics.weights.target_ppc = 512;
    prev = moments(p);
    p.control_weights(f, 0, 4 + 2 * cycle);
    conserved(prev, moments(p));
    if (cycle % 2)
      reverse(p.particles);
  }
  const auto final = moments(p);
  conserved(initial, final);
  double kurtosis_error = 0;
  for (int d = 0; d < 3; ++d) {
    const double k0 =
        static_cast<double>(initial[11 + d] * initial[0] / (initial[8 + d] * initial[8 + d]));
    const double k1 = static_cast<double>(final[11 + d] * final[0] / (final[8 + d] * final[8 + d]));
    PS_PETSC(PetscPrintf(comm, "weight_kurtosis axis=%d before=%.12g after=%.12g\n", d, k0, k1));
    kurtosis_error = std::max(kurtosis_error, std::abs(k1 - k0));
    require(std::abs(k1 - k0) < .08 && std::abs(k1 - 3) < .12,
            "100 resampling cycles changed Maxwellian kurtosis");
  }
  PS_PETSC(PetscPrintf(
      comm, "PASS weight_100_cycles particles=%llu kurtosis_error=%.12g fingerprint=%llu\n",
      (unsigned long long)p.count(), kurtosis_error, (unsigned long long)fingerprint(p)));
  // Surface substeps may split, but must not merge into a bulk particle.
  ParticleSet event(mesh);
  event.configure(model);
  event.physics.weights.mode = "split_merge";
  event.physics.weights.max_ppc = 4;
  event.physics.weights.target_ppc = 1;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int j = 0; j < 8; ++j) {
      auto a = event.create_particle(ci, 0, mesh.cells[ci].center(), {}, mesh.cells[ci].volume / 8);
      a.end_kick = .003;
      event.particles.push_back(a);
    }
  const auto count = event.count();
  event.control_weights(f, .01, 1);
  require(event.count() == count && event.weight_merges == 0,
          "Merged particles across surface/source substeps");
  // Exact positive reduction: a wide exponent range and a half-ULP tie plus sticky bit.
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  WeightSum sum;
  const double values[]{1., 0x1p-53, 0x1p-100, 0x1p-1074};
  for (int i = 0; i < 4; ++i)
    if (i % size == rank)
      sum.add(values[i]);
  require(sum.global(comm) == std::nextafter(1., 2.),
          "Reproducible unequal weight sum rounding failed");
  Physics feedback_model = model;
  feedback_model.species[0].inflow_tags = {11};
  feedback_model.reservoirs[11].density_matched = true;
  feedback_model.reservoirs[11].layer_width = .5;
  ParticleSet feedback(mesh);
  feedback.configure(feedback_model);
  feedback.particles = p.particles;
  feedback.update_reservoirs(.01);
  WeightSum reference;
  for (const auto &a : p.particles)
    if (feedback.reservoir_layers.at(11).contains(mesh.cells[a.cell]))
      reference.add(a.weight);
  const double density = reference.global(comm) / feedback.reservoir_layers.at(11).volume;
  require(feedback.reservoir_feedback.at({11, 0}).measured_density == density,
          "Variable-weight reservoir measurement differs from exact sum");
  PS_PETSC(PetscPrintf(comm, "PASS weight_reservoir density=%.17g log_scale=%.17g\n", density,
                       feedback.reservoir_feedback.at({11, 0}).log_scale));
  // Restart stores the only RNG counters needed by resampling: existing cell birth counters.
  p.deposit(f);
  f.solve();
  RunState run;
  run.step = 204;
  run.physics = p.physics;
  run.initial_charge = p.plasma_charge();
  const auto path = directory + "/weights.h5";
  write_state(mesh, f, p, run, path);
  const auto saved = read_run_state(path, comm);
  auto restored_mesh = read_mesh_state(path, comm);
  Field rf(restored_mesh, 1, [](const Node &n) { return .3 + .7 * n.x[2]; });
  ParticleSet restored(restored_mesh);
  restored.configure(saved.physics);
  restore_state(path, restored, rf);
  require(fingerprint(restored) == fingerprint(p), "Weight checkpoint particle state differs");
  p.physics.weights.mode = restored.physics.weights.mode = "split";
  p.physics.weights.target_ppc = restored.physics.weights.target_ppc = 2048;
  p.control_weights(f, 0, 205);
  restored.control_weights(rf, 0, 205);
  require(fingerprint(restored) == fingerprint(p), "Weight checkpoint continuation differs");
  PS_PETSC(PetscPrintf(
      comm, "PASS weight_restart_and_exact_sum fingerprint=%llu\nWEIGHT VERIFICATIONS PASSED\n",
      (unsigned long long)fingerprint(p)));
}
} // namespace ps
