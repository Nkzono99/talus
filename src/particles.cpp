#include "plasmasim/particles.hpp"
#include "plasmasim/parallel.hpp"
#include <algorithm>
#include <numeric>
#include <type_traits>

namespace ps {
namespace {
// Trace independently until a physical boundary, a remote rank or the end of
// the segment. Shared surface charge, particle IDs and ledgers are updated later
// on the initial thread, in input-particle order.
int trace_to_event(Particle &p, const Mesh &mesh) {
  while (p.remaining > 0) {
    require(++p.crossings <= 100000,
            "Particle exceeded face-crossing budget; reduce dt or improve mesh quality");
    const auto &c = mesh.cells.at(p.cell);
    require(c.material == 1, "Particle entered dielectric volume");
    const auto a = c.barycentric(p.x), b = c.barycentric(p.x + p.remaining * p.v);
    require(*std::min_element(a.begin(), a.end()) >= -c.barycentric_tolerance(p.x, 1e-8),
            "Particle lost during cell walk");
    const double exit_tolerance = c.barycentric_tolerance(p.x + p.remaining * p.v, 1e-12);
    int face = -1;
    double fraction = 2;
    for (int i = 0; i < 4; ++i)
      if (b[i] < -exit_tolerance && a[i] - b[i] > 0) {
        // Projection roundoff must not turn a tangent hop/slide back into a
        // collision with the very plane that constrains it.
        if (p.wall_mode && c.boundary[i] > 0 && c.boundary[i] != 40 &&
            dot(c.outward(i), p.wall_normal) > 1 - 1e-10 &&
            std::abs(a[i]) <= c.barycentric_tolerance(p.x, 1e-10))
          continue;
        const double t = std::max(0., a[i]) / (a[i] - b[i]);
        if (t < fraction) {
          fraction = t;
          face = i;
        }
      }
    if (face < 0) {
      p.x = p.x + p.remaining * p.v;
      p.remaining = 0;
      return -1;
    }
    require(fraction <= 1 + 1e-10, "Invalid face intersection");
    p.x = p.x + (std::clamp(fraction, 0., 1.) * p.remaining) * p.v;
    p.remaining *= std::max(0., 1 - fraction);
    if (c.boundary[face] > 0 && c.boundary[face] != 40)
      return face;
    p.x = p.x + c.neighbor_shift[face];
    const int rank = c.neighbor_rank[face];
    require(rank >= 0 && rank < mesh.size, "Missing cell neighbor");
    p.cell = c.neighbor_cell[face];
    if (rank != mesh.rank)
      return 4 + rank;
  }
  return -1;
}
} // namespace
void ParticleSet::initialize(int ppc, double density, double ion_mass, double ion_temperature,
                             std::uint64_t seed) {
  require(ppc > 0 && ppc <= 1000000, "ppc must be in [1,1000000]");
  require(is_finite(density) && density > 0 && is_finite(ion_mass) && ion_mass > 0 &&
              is_finite(ion_temperature) && ion_temperature >= 0,
          "Invalid species parameters");
  require(particles.empty(), "Particle initialization requires an empty set");
  std::vector<std::size_t> offsets(mesh.cells.size() + 1);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    offsets[ci + 1] =
        offsets[ci] + (mesh.cells[ci].material == 1 ? 2 * static_cast<std::size_t>(ppc) : 0);
  particles.resize(offsets.back());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    if (c.material != 1)
      return;
    auto next = offsets[ci];
    for (int j = 0; j < ppc; ++j) {
      auto rng = Random::initial(seed, c.id, j);
      std::array<double, 4> w{};
      double sum = 0;
      for (auto &v : w) {
        v = -std::log(rng.uniform());
        sum += v;
      }
      V3 x{};
      for (int i = 0; i < 4; ++i)
        x = x + (w[i] / sum) * c.x[i];
      for (int species = 0; species < 2; ++species) {
        Particle p;
        p.id =
            2 * (static_cast<std::uint64_t>(c.id) * static_cast<std::uint64_t>(ppc) + j) + species;
        p.random_state = Random::particle(seed, p.id).state();
        p.x = x;
        p.cell = static_cast<int>(ci);
        p.species = species;
        p.weight = density * c.volume / ppc;
        p.charge = species == 0 ? -1 : 1;
        p.mass = species == 0 ? 1 : ion_mass;
        const double thermal = species == 0 ? 1 : std::sqrt(ion_temperature / ion_mass);
        for (auto &v : p.v)
          v = thermal * rng.normal();
        particles[next++] = p;
      }
    }
  });
}
void ParticleSet::deposit(Field &field) const {
  field.clear_load();
  std::vector<FaceLoad> load(mesh.cells.size());
  // A stable cell index needs O(Nparticles+Ncells) storage, independent of the
  // number of threads. Avoid thread-private copies of the complete charge mesh.
  std::vector<std::size_t> offsets(mesh.cells.size() + 1), indices(particles.size());
  for (const auto &p : particles) {
    require(p.cell >= 0 && static_cast<std::size_t>(p.cell) < mesh.cells.size(),
            "Invalid deposition cell");
    ++offsets[p.cell + 1];
  }
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  auto cursor = offsets;
  for (std::size_t i = 0; i < particles.size(); ++i)
    indices[cursor[particles[i].cell]++] = i;
  std::vector<std::size_t>().swap(cursor);
  parallel_for(mesh.cells.size(), [&](std::size_t c) {
    for (auto j = offsets[c]; j < offsets[c + 1]; ++j) {
      const auto &p = particles[indices[j]];
      const auto w = mesh.cells[c].barycentric(p.x);
      require(*std::min_element(w.begin(), w.end()) >=
                  -mesh.cells[c].barycentric_tolerance(p.x, 1e-9),
              "Particle outside its owning cell during deposition");
      for (int i = 0; i < 4; ++i)
        load[c][i] += p.weight * p.charge * w[i];
    }
    for (const auto &f : surface[c])
      for (int i = 0; i < 4; ++i)
        load[c][i] += f[i];
  });
  for (std::size_t c = 0; c < mesh.cells.size(); ++c)
    field.add(mesh.cells[c], load[c]);
  field.assemble_load();
}
void ParticleSet::kick(const Field &field, double dt) {
  parallel_for(particles.size(), [&](std::size_t i) {
    auto &p = particles[i];
    p.v = boris_velocity(p.v, field.electric.at(p.cell), physics.magnetic, p.charge / p.mass, dt);
    require(is_finite(dot(p.v, p.v)), "Nonfinite particle velocity");
  });
}
void ParticleSet::drift(double dt, bool prepared, const Field *field) {
  static_assert(std::is_trivially_copyable<Particle>::value, "Particle wire format must be POD");
  require(is_finite(dt) && dt > 0, "dt must be positive and finite");
  std::vector<Particle> active;
  active.swap(particles);
  particles.reserve(active.size());
  for (auto &p : active) {
    if (!prepared) {
      p.remaining = dt;
      p.crossings = 0;
      p.end_kick = 0;
      p.wall_mode = p.hops = p.zero_elapsed_hits = 0;
      p.hop_tail = 0;
      p.last_hit_remaining = -1;
    }
  }
  int pending = 1;
  while (pending) {
    std::vector<std::vector<Particle>> outgoing(mesh.size);
    while (!active.empty()) {
      std::vector<int> terminal(active.size());
      parallel_for(active.size(),
                   [&](std::size_t i) { terminal[i] = trace_to_event(active[i], mesh); });
      std::vector<Particle> retry;
      for (std::size_t i = 0; i < active.size(); ++i) {
        auto p = active[i];
        int face = terminal[i];
        if (face < 0 && p.wall_mode == 1) {
          // The cell walk has consumed this hop, including tangent cell/rank
          // crossings. Recover the incident endpoint velocity on the local face.
          p.remaining = p.hop_tail;
          p.hop_tail = 0;
          p.v = p.hop_velocity;
          p.end_kick = p.remaining; // endpoint velocity needs no backward kick
          p.wall_mode = 0;
          const auto &cell = mesh.cells.at(p.cell);
          const auto weights = cell.barycentric(p.x);
          for (int f = 0; f < 4; ++f)
            if (cell.boundary[f] > 0 && cell.boundary[f] != 40 &&
                dot(cell.outward(f), p.wall_normal) > 1 - 1e-10 &&
                std::abs(weights[f]) <= cell.barycentric_tolerance(p.x, 1e-9)) {
              face = f;
              break;
            }
          if (face < 0) {
            // A finite face can end during a tangent hop. Resume free flight
            // from its endpoint; no fictitious surface event beyond that edge.
            p.segment_electric = field->electric.at(p.cell);
            p.end_kick = .5 * p.remaining;
            p.v = boris_velocity(p.v, p.segment_electric, physics.magnetic, p.charge / p.mass,
                                 p.end_kick);
            retry.push_back(p);
            continue;
          }
        }
        if (face < 0) {
          particles.push_back(p);
          continue;
        }
        if (face >= 4) {
          outgoing[face - 4].push_back(p);
          ++migrations;
          continue;
        }
        const auto &c = mesh.cells.at(p.cell);
        const int boundary = c.boundary[face];
        const auto hit_velocity = field
                                      ? boris_velocity(p.v, p.segment_electric, physics.magnetic,
                                                       p.charge / p.mass, p.end_kick - p.remaining)
                                      : p.v;
        // A different wall may interrupt a hop. Its event uses the elapsed hop
        // time, then restores the unspent part of the full timestep.
        p.remaining += p.hop_tail;
        p.hop_tail = 0;
        p.wall_mode = 0;
        if (p.last_hit_remaining >= 0 &&
            p.last_hit_remaining - p.remaining <= 16 * std::numeric_limits<double>::epsilon() * dt)
          ++p.zero_elapsed_hits;
        else
          p.zero_elapsed_hits = 0;
        require(p.zero_elapsed_hits < 16,
                "Zero-elapsed surface re-hit loop after reflection; hop/slide invariant failed");
        p.last_hit_remaining = p.remaining;
        const double hit_energy = .5 * p.mass * dot(hit_velocity, hit_velocity);
        if (physics.reservoir(boundary)) {
          external_charge -= p.charge * p.weight;
          external_energy -= hit_energy * p.weight;
          ++escaped;
          continue;
        }
        const auto law = physics.surface(boundary);
        auto rng = Random::restore_particle(p.id, p.random_state);
        if (law.yield_max > 0) {
          const auto &secondary = physics.species.at(law.emitted_species);
          const auto number = stochastic_count(
              law.secondary_yield(hit_energy) * p.weight / secondary.macro_weight, rng);
          emit_electrons(p.cell, face, p.x, p.remaining, law.secondary_temperature, number, rng,
                         field, retry);
        }
        const double draw = rng.uniform();
        if (draw < law.specular + law.diffuse + law.backscatter) {
          const auto normal = c.outward(face);
          if (draw < law.specular)
            p.v = hit_velocity - (2 * dot(hit_velocity, normal)) * normal;
          else if (draw < law.specular + law.diffuse)
            p.v = norm(hit_velocity) * cosine_direction(-1. * normal, rng);
          else
            p.v = -1. * hit_velocity;
          reflection_heat += law.energy_loss * hit_energy * p.weight;
          p.v = std::sqrt(1 - law.energy_loss) * p.v;
          ++reflected;
          if (field) {
            const auto reflected_velocity = p.v;
            p.segment_electric = field->electric.at(p.cell);
            p.end_kick = .5 * p.remaining;
            p.v = boris_velocity(p.v, p.segment_electric, physics.magnetic, p.charge / p.mass,
                                 p.end_kick);
            if (dot(p.v, normal) > 0 && p.remaining > 0) {
              const double u = -dot(reflected_velocity, normal);
              const double acceleration = p.charge / p.mass * dot(p.segment_electric, normal);
              const double tau = acceleration > 0 ? 2 * u / acceleration : 0;
              p.wall_normal = normal;
              if (acceleration > 0 && u > 0 && tau >= 1e-6 * dt &&
                  tau < p.remaining && p.hops < 1000) {
                p.hop_tail = p.remaining - tau;
                p.remaining = tau;
                p.end_kick = .5 * tau;
                p.v = boris_velocity(reflected_velocity, p.segment_electric, physics.magnetic,
                                     p.charge / p.mass, p.end_kick);
                p.v = p.v - dot(p.v, normal) * normal;
                p.hop_velocity = boris_velocity(reflected_velocity, p.segment_electric,
                                                physics.magnetic, p.charge / p.mass, tau);
                // E sets the parabolic normal return. For B != 0 retain the
                // Boris tangent update, with the prescribed normal return u.
                if (dot(physics.magnetic, physics.magnetic) > 0)
                  p.hop_velocity = p.hop_velocity + (u - dot(p.hop_velocity, normal)) * normal;
                p.wall_mode = 1;
                ++p.hops;
                ++surface_hops;
              } else {
                const double vn = dot(p.v, normal);
                p.v = p.v - vn * normal;
                sliding_heat += .5 * p.mass * p.weight * vn * vn;
                p.wall_mode = 2;
                ++surface_slides;
              }
            }
          }
          p.random_state = rng.state();
          retry.push_back(p);
        } else {
          surface_transfer(p.cell, face, p.x, p.charge * p.weight);
          if (boundary == 10 || boundary == 11)
            ++electrode_hits;
          else
            ++dielectric_hits;
          absorbed_energy += hit_energy * p.weight;
        }
      }
      active.swap(retry);
    }
    active.clear();
    // Only particle payload is exchanged. O(P) count metadata is a documented MVP limit.
    std::vector<int> sc(mesh.size), rc(mesh.size), sd(mesh.size), rd(mesh.size);
    for (int r = 0; r < mesh.size; ++r)
      sc[r] = mpi_count(outgoing[r].size() * sizeof(Particle));
    MPI_Alltoall(sc.data(), 1, MPI_INT, rc.data(), 1, MPI_INT, mesh.comm);
    std::size_t ns = 0, nr = 0;
    for (int r = 0; r < mesh.size; ++r) {
      sd[r] = mpi_count(ns);
      rd[r] = mpi_count(nr);
      ns += sc[r];
      nr += rc[r];
    }
    mpi_count(ns);
    mpi_count(nr);
    std::vector<Particle> send(ns / sizeof(Particle));
    active.resize(nr / sizeof(Particle));
    for (int r = 0; r < mesh.size; ++r)
      std::copy(outgoing[r].begin(), outgoing[r].end(), send.begin() + sd[r] / sizeof(Particle));
    std::vector<std::vector<Particle>>().swap(outgoing);
    MPI_Alltoallv(send.data(), sc.data(), sd.data(), MPI_BYTE, active.data(), rc.data(), rd.data(),
                  MPI_BYTE, mesh.comm);
    int local = active.empty() ? 0 : 1;
    MPI_Allreduce(&local, &pending, 1, MPI_INT, MPI_MAX, mesh.comm);
  }
}
double ParticleSet::plasma_charge() const {
  double q = 0;
  for (const auto &p : particles)
    q += p.weight * p.charge;
  return global_sum(q, mesh.comm);
}
double ParticleSet::surface_charge() const {
  double q = 0;
  for (const auto &c : surface)
    for (const auto &f : c)
      for (double v : f)
        q += v;
  return global_sum(q, mesh.comm);
}
double ParticleSet::kinetic_energy() const {
  double k = 0;
  for (const auto &p : particles)
    k += .5 * p.mass * p.weight * dot(p.v, p.v);
  return global_sum(k, mesh.comm);
}
std::uint64_t ParticleSet::count() const {
  std::uint64_t n = particles.size(), total = 0;
  MPI_Allreduce(&n, &total, 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
  return total;
}
} // namespace ps
