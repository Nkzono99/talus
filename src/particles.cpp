#include "plasmasim/particles.hpp"
#include <algorithm>
#include <numeric>
#include <type_traits>

namespace ps {
namespace {
// Counter-independent stream per global cell/particle: rank count cannot change initialization.
std::uint64_t splitmix(std::uint64_t &state) {
  std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
double uniform(std::uint64_t &state) {
  // 52 bits leave room for the midpoint without rounding the largest value to 1.
  return (static_cast<double>(splitmix(state) >> 12) + .5) * 0x1.0p-52;
}
double gaussian(std::uint64_t &state) {
  double a = uniform(state), b = uniform(state);
  return std::sqrt(-2 * std::log(a)) * std::cos(2 * pi * b);
}
} // namespace
void ParticleSet::initialize(int ppc, double density, double ion_mass, double ion_temperature,
                             std::uint64_t seed) {
  require(ppc > 0 && ppc <= 1000000, "ppc must be in [1,1000000]");
  require(std::isfinite(density) && density > 0 && std::isfinite(ion_mass) && ion_mass > 0 &&
              std::isfinite(ion_temperature) && ion_temperature >= 0,
          "Invalid species parameters");
  require(particles.empty(), "Particle initialization requires an empty set");
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    if (c.material != 1)
      continue;
    for (int j = 0; j < ppc; ++j) {
      std::uint64_t state = seed ^ (static_cast<std::uint64_t>(c.id) * 0xd1342543de82ef95ULL) ^
                            static_cast<std::uint64_t>(j);
      std::array<double, 4> w{};
      double sum = 0;
      for (auto &v : w) {
        v = -std::log(uniform(state));
        sum += v;
      }
      V3 x{};
      for (int i = 0; i < 4; ++i)
        x = x + (w[i] / sum) * c.x[i];
      for (int species = 0; species < 2; ++species) {
        Particle p;
        p.id =
            2 * (static_cast<std::uint64_t>(c.id) * static_cast<std::uint64_t>(ppc) + j) + species;
        p.x = x;
        p.cell = static_cast<int>(ci);
        p.species = species;
        p.weight = density * c.volume / ppc;
        p.charge = species == 0 ? -1 : 1;
        p.mass = species == 0 ? 1 : ion_mass;
        const double thermal = species == 0 ? 1 : std::sqrt(ion_temperature / ion_mass);
        for (auto &v : p.v)
          v = thermal * gaussian(state);
        particles.push_back(p);
      }
    }
  }
}
void ParticleSet::deposit(Field &field) const {
  field.clear_load();
  std::vector<FaceLoad> load(mesh.cells.size());
  for (const auto &p : particles) {
    const auto &c = mesh.cells.at(p.cell);
    auto w = c.barycentric(p.x);
    require(*std::min_element(w.begin(), w.end()) >= -1e-9,
            "Particle outside its owning cell during deposition");
    for (int i = 0; i < 4; ++i)
      load[p.cell][i] += p.weight * p.charge * w[i];
  }
  for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
    for (const auto &f : surface[c])
      for (int i = 0; i < 4; ++i)
        load[c][i] += f[i];
    field.add(mesh.cells[c], load[c]);
  }
  field.assemble_load();
}
void ParticleSet::kick(const Field &field, double dt) {
  for (auto &p : particles) {
    p.v = p.v + (dt * p.charge / p.mass) * field.electric.at(p.cell);
    require(std::isfinite(dot(p.v, p.v)), "Nonfinite particle velocity");
  }
}
void ParticleSet::drift(double dt) {
  static_assert(std::is_trivially_copyable<Particle>::value, "Particle wire format must be POD");
  require(std::isfinite(dt) && dt > 0, "dt must be positive and finite");
  std::vector<Particle> active;
  active.swap(particles);
  for (auto &p : active) {
    p.remaining = dt;
    p.crossings = 0;
  }
  int pending = 1;
  while (pending) {
    std::vector<std::vector<Particle>> outgoing(mesh.size);
    for (auto p : active) {
      bool alive = true, moved = false;
      while (p.remaining > 0) {
        require(++p.crossings <= 100000,
                "Particle exceeded face-crossing budget; reduce dt or improve mesh quality");
        const auto &c = mesh.cells.at(p.cell);
        require(c.material == 1, "Particle entered dielectric volume");
        const auto a = c.barycentric(p.x);
        const V3 end = p.x + p.remaining * p.v;
        const auto b = c.barycentric(end);
        require(*std::min_element(a.begin(), a.end()) >= -1e-8, "Particle lost during cell walk");
        int face = -1;
        double fraction = 2;
        for (int i = 0; i < 4; ++i)
          if (b[i] < -1e-12 && a[i] - b[i] > 0) {
            double t = std::max(0., a[i]) / (a[i] - b[i]);
            if (t < fraction) {
              fraction = t;
              face = i;
            }
          }
        if (face < 0) {
          p.x = end;
          p.remaining = 0;
          break;
        }
        require(fraction <= 1 + 1e-10, "Invalid face intersection");
        p.x = p.x + (std::clamp(fraction, 0., 1.) * p.remaining) * p.v;
        p.remaining *= std::max(0., 1 - fraction);
        const int boundary = c.boundary[face];
        if (boundary == 30) {
          auto w = c.barycentric(p.x);
          double total = 0;
          for (int i = 0; i < 4; ++i) {
            w[i] = i == face ? 0 : std::max(0., w[i]);
            total += w[i];
          }
          require(total > 0, "Invalid surface barycentric weights");
          for (int i = 0; i < 4; ++i)
            surface[p.cell][face][i] += p.charge * p.weight * w[i] / total;
          ++dielectric_hits;
          absorbed_energy += .5 * p.mass * p.weight * dot(p.v, p.v);
          alive = false;
          break;
        } else if (boundary == 10 || boundary == 11) {
          electrode_charge += p.charge * p.weight;
          ++electrode_hits;
          absorbed_energy += .5 * p.mass * p.weight * dot(p.v, p.v);
          alive = false;
          break;
        } else if (boundary == 20) {
          const V3 normal = c.outward(face);
          p.v = p.v - (2 * dot(p.v, normal)) * normal;
        } else {
          const int rank = c.neighbor_rank[face];
          require(rank >= 0 && rank < mesh.size, "Missing cell neighbor");
          p.cell = c.neighbor_cell[face];
          if (rank != mesh.rank) {
            outgoing[rank].push_back(p);
            ++migrations;
            moved = true;
            break;
          }
        }
      }
      if (alive && !moved)
        particles.push_back(p);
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
