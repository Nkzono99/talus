#include "talus/distributed.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <numeric>
#include <set>

namespace ps {
void WeightControl::validate(const std::vector<Species> &species) const {
  require(is_finite(merge_max_ratio) && merge_max_ratio >= 0,
          "-weight_merge_max_ratio must be finite and nonnegative (0 disables the birth-weight cap)");
  require(mode == "none" || mode == "split" || mode == "split_merge",
          "-weight_control must be none, split or split_merge");
  require(is_finite(target_ppc) && target_ppc > 0 && target_ppc <= 1000000,
          "-weight_target_ppc must be in (0,1000000]");
  require(is_finite(split_factor) && split_factor >= 2,
          "-weight_split_factor must be finite and >= 2");
  require(is_finite(jitter) && jitter > 0 && jitter <= .5, "-weight_jitter must be in (0,0.5]");
  require(is_finite(velocity_width) && velocity_width > 0 && velocity_width <= 4,
          "-weight_merge_velocity_width must be in (0,4] thermal standard deviations");
  require(every > 0 && max_ppc >= 4 && max_ppc <= 1000000,
          "-weight_every must be positive; -weight_max_ppc must be in [4,1000000]");
  require(is_finite(distance) && distance >= 0 && (distance == 0 || !surface_tags.empty()),
          "-weight_surface_distance must be nonnegative and requires -weight_surface_tags");
  for (int tag : surface_tags)
    require(tag > 0 && tag != 40, "Invalid -weight_surface_tags");
  require(reference_density.empty() || reference_density.size() == 1 ||
              reference_density.size() == species.size(),
          "-weight_reference_density needs one value or one per species");
  for (double n : reference_density)
    require(is_finite(n) && n > 0, "-weight_reference_density must be positive and finite");
  if (mode != "none")
    for (const auto &s : species)
      require(!reference_density.empty() || s.density > 0,
              "Weight control for zero-density species requires -weight_reference_density");
}
namespace {
struct Triangle {
  std::array<V3, 3> x;
};
double segment_distance(const V3 &p, const V3 &a, const V3 &b) {
  const auto e = b - a;
  return norm(p - (a + std::clamp(dot(p - a, e) / dot(e, e), 0., 1.) * e));
}
double triangle_distance(const V3 &p, const Triangle &t) {
  const auto a = t.x[0], u = t.x[1] - a, v = t.x[2] - a, n = cross(u, v);
  const double n2 = dot(n, n), plane = dot(p - a, n) / n2;
  const auto q = p - plane * n - a;
  const double s = dot(cross(q, v), n) / n2, r = dot(cross(u, q), n) / n2;
  if (s >= 0 && r >= 0 && s + r <= 1)
    return std::abs(plane) * std::sqrt(n2);
  return std::min({segment_distance(p, t.x[0], t.x[1]), segment_distance(p, t.x[1], t.x[2]),
                   segment_distance(p, t.x[2], t.x[0])});
}
// Startup-only BVH; no O(Ncell*Nface) scan and no retained global surface geometry.
class SurfaceDistance {
  struct Node {
    V3 lo{}, hi{};
    std::size_t begin, end, right = 0;
  };
  std::vector<Triangle> triangles;
  std::vector<Node> nodes;
  std::size_t build(std::size_t begin, std::size_t end) {
    Node n;
    n.begin = begin;
    n.end = end;
    n.lo.fill(std::numeric_limits<double>::max());
    n.hi.fill(-std::numeric_limits<double>::max());
    for (auto i = begin; i < end; ++i)
      for (const auto &x : triangles[i].x)
        for (int d = 0; d < 3; ++d) {
          n.lo[d] = std::min(n.lo[d], x[d]);
          n.hi[d] = std::max(n.hi[d], x[d]);
        }
    auto index = nodes.size();
    nodes.push_back(n);
    if (end - begin > 8) {
      const auto span = n.hi - n.lo;
      const int d = std::max_element(span.begin(), span.end()) - span.begin();
      const auto mid = begin + (end - begin) / 2;
      std::nth_element(triangles.begin() + begin, triangles.begin() + mid, triangles.begin() + end,
                       [d](const Triangle &a, const Triangle &b) {
                         return a.x[0][d] + a.x[1][d] + a.x[2][d] <
                                b.x[0][d] + b.x[1][d] + b.x[2][d];
                       });
      build(begin, mid);
      nodes[index].right = build(mid, end);
    }
    return index;
  }
  bool near(std::size_t i, const V3 &x, double distance) const {
    const auto &n = nodes[i];
    double d2 = 0;
    for (int k = 0; k < 3; ++k) {
      const double d = std::max({n.lo[k] - x[k], x[k] - n.hi[k], 0.});
      d2 += d * d;
    }
    if (d2 > distance * distance)
      return false;
    if (n.right)
      return near(i + 1, x, distance) || near(n.right, x, distance);
    for (auto j = n.begin; j < n.end; ++j)
      if (triangle_distance(x, triangles[j]) <= distance)
        return true;
    return false;
  }

public:
  explicit SurfaceDistance(std::vector<Triangle> t) : triangles(std::move(t)) {
    if (!triangles.empty())
      build(0, triangles.size());
  }
  bool near(const V3 &x, double d) const { return !nodes.empty() && near(0, x, d); }
};
V3 jitter(const Cell &c, const V3 &x, double fraction, Random &rng) {
  // Opposite offsets stay in the convex tetrahedron and retain its charge center.
  V3 d{};
  for (int k = 1; k < 4; ++k)
    d = d + (rng.uniform() - .5) * (c.x[k] - c.x[0]);
  const auto b = c.barycentric(x);
  double scale = 1;
  for (int k = 0; k < 4; ++k) {
    const double change = std::abs(dot(c.grad[k], d));
    if (change > 0)
      scale = std::min(scale, std::max(0., b[k]) / change);
  }
  return (fraction * scale) * d;
}
long double potential_energy(const Field &f, const Particle &p, double charge) {
  const auto &c = f.mesh.cells[p.cell];
  const auto b = c.barycentric(p.x);
  long double phi = 0;
  for (int k = 0; k < 4; ++k)
    phi += static_cast<long double>(b[k]) * f.potential[c.node[k]];
  return static_cast<long double>(charge) * p.weight * phi;
}
long double particle_kinetic(const Particle &p, double mass) {
  long double v2 = 0;
  for (double v : p.v)
    v2 += static_cast<long double>(v) * v;
  return .5L * mass * p.weight * v2;
}
V3 velocity_bin(const V3 &v, const Species &s, const V3 &width) {
  V3 key{};
  for (int d = 0; d < 3; ++d) {
    const double dv = width[d];
    // A cold direction merges only exactly equal velocities.
    key[d] = dv > 0 ? std::floor((v[d] - s.drift[d]) / dv) : v[d];
    require(is_finite(key[d]), "Velocity exceeds weight-control bin range");
  }
  return key;
}
} // namespace

void ParticleSet::configure_weights() {
  const auto &w = physics.weights;
  weight_selected.clear();
  if (w.mode == "none")
    return;
  weight_selected.assign(mesh.cells.size(), w.surface_tags.empty());
  if (w.surface_tags.empty())
    return;
  std::vector<Triangle> local;
  for (int tag : w.surface_tags) {
    std::uint64_t count = 0;
    for (const auto &c : mesh.cells)
      if (c.material == 1)
        for (int f = 0; f < 4; ++f)
          if (c.boundary[f] == tag) {
            Triangle t;
            int k = 0;
            for (int j = 0; j < 4; ++j)
              if (j != f)
                t.x[k++] = c.x[j];
            local.push_back(t);
            ++count;
          }
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
    require(count > 0, "-weight_surface_tags includes an absent plasma surface tag");
  }
  SurfaceDistance distance(allgather_records(local, mesh.comm));
  const auto length = mesh.upper - mesh.lower;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    if (c.material != 1)
      continue;
    // distance=0 selects adjacent cells, including their volume, not just centers on faces.
    for (int tag : c.boundary)
      if (std::find(w.surface_tags.begin(), w.surface_tags.end(), tag) != w.surface_tags.end())
        weight_selected[ci] = 1;
    const auto x = c.center();
    for (int i = -mesh.options.periodic[0]; i <= mesh.options.periodic[0] && !weight_selected[ci];
         ++i)
      for (int j = -mesh.options.periodic[1]; j <= mesh.options.periodic[1] && !weight_selected[ci];
           ++j)
        for (int k = -mesh.options.periodic[2];
             k <= mesh.options.periodic[2] && !weight_selected[ci]; ++k)
          weight_selected[ci] =
              distance.near(x + V3{i * length[0], j * length[1], k * length[2]}, w.distance);
  }
}

namespace {
// A species in a cell, as far as the weights go. Most need nothing, and their particles are not touched.
struct WeightNeed {
  double target = 0, limit = std::numeric_limits<double>::infinity(); // the wanted weight; a heavier one than limit is split
  // After the splits, for the merging:
  double count = 0, lightest = std::numeric_limits<double>::infinity();
  bool merge = false;
};
} // namespace
std::vector<int> ParticleSet::control_weights(const Field &field, double dt, std::uint64_t step) {
  weight_control_seconds = 0;
  const auto &w = physics.weights;
  if (!w.due(step)) return {};
  const double start = MPI_Wtime();
  require(weight_selected.size() == mesh.cells.size(), "Unconfigured weight-control cell mask");
  const auto ns = physics.species.size();
  const bool merging = w.mode == "split_merge";
  std::vector<double> densities, merged_weights; // by species: the reference density, the cap by the birth weight
  for (std::size_t si = 0; si < ns; ++si) {
    const auto &s = physics.species[si];
    densities.push_back(w.reference_density.empty() ? s.density : w.reference_density[w.reference_density.size() == 1 ? 0 : si]);
    merged_weights.push_back(w.merge_max_ratio > 0 ? w.merge_max_ratio * s.macro_weight : std::numeric_limits<double>::infinity());
  }
  std::vector<WeightNeed> needs(mesh.cells.size() * ns);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    if (weight_selected[ci] && mesh.cells[ci].material == 1)
      for (std::size_t si = 0; si < ns; ++si) {
        auto &need = needs[ci * ns + si];
        need.target = densities[si] * mesh.cells[ci].volume / w.target_ppc;
        require(is_finite(need.target) && need.target > 0, "Nonfinite/underflow target macro-particle weight");
        need.limit = w.split_factor * need.target;
      }
  const auto need_of = [&](std::size_t i) -> WeightNeed & {
    return needs[static_cast<std::size_t>(particles.cell(i)) * ns + particles.species(i)];
  };
  // Take out the particles to split, and the groups in which three might merge into two. All others stay
  // where they are.
  std::vector<std::uint32_t> places;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    require(static_cast<std::size_t>(particles.cell(i)) < mesh.cells.size(), "Invalid weight-control cell");
    auto &need = need_of(i);
    const double weight = particles.weight[i];
    const bool heavy = weight > need.limit;
    if (heavy) places.push_back(static_cast<std::uint32_t>(i));
    if (!merging) continue;
    const double number = heavy ? std::floor(weight / need.target) : 1;
    need.count += number;
    need.lightest = std::min(need.lightest, weight / number);
  }
  if (merging) {
    bool any = false;
    for (std::size_t k = 0; k < needs.size(); ++k) {
      auto &need = needs[k];
      // Two merged particles hold at most 2 max_weight; the margin is far above the round-off of their sum.
      need.merge = need.target > 0 && need.count > w.max_ppc &&
                   3 * need.lightest <= 2 * std::min(need.limit, merged_weights[k % ns]) * (1 + 1e-12);
      any = any || need.merge;
    }
    if (any) {
      places.clear();
      for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto &need = need_of(i);
        if (need.merge || particles.weight[i] > need.limit) places.push_back(static_cast<std::uint32_t>(i));
      }
    }
  }
  std::vector<int> changed;
  if (places.empty()) {
    weight_control_seconds = MPI_Wtime() - start;
    return changed;
  }
  // The births in a cell count in the order of the species and of the parents, wherever these are stored.
  struct Parent {
    int cell, species;
    std::uint64_t id;
    std::uint32_t place;
  };
  std::vector<Parent> parents;
  std::vector<std::array<std::size_t, 2>> others;
  std::size_t next = 0;
  for (const auto i : places) {
    const auto tag = particles.tag[i];
    parents.push_back({ParticleStore::cell_of(tag), ParticleStore::species_of(tag), particles.record(tag).id, i});
    if (i > next) others.push_back({next, i});
    next = i + std::size_t{1};
  }
  if (next < particles.size()) others.push_back({next, particles.size()});
  std::sort(parents.begin(), parents.end(), [](const Parent &a, const Parent &b) {
    return std::tie(a.cell, a.species, a.id) < std::tie(b.cell, b.species, b.id);
  });
  std::vector<Particle> taken, result;
  taken.reserve(parents.size());
  for (const auto &parent : parents) {
    taken.push_back(particles[parent.place]);
    particles.release(particles.tag[parent.place]);
  }
  particles.keep(others);
  std::vector<V3> widths(ns);
  for (std::size_t si = 0; si < widths.size(); ++si)
    for (int d = 0; d < 3; ++d)
      widths[si][d] = w.velocity_width *
          std::sqrt(physics.species[si].temperature[d] / physics.species[si].mass);
  for (std::size_t begin = 0; begin < taken.size();) {
    auto end = begin + 1;
    const int ci = taken[begin].cell, si = taken[begin].species;
    while (end < taken.size() && taken[end].cell == ci && taken[end].species == si)
      ++end;
    if (changed.empty() || changed.back() != ci) changed.push_back(ci);
    const auto &c = mesh.cells[ci];
    const auto &need = needs[static_cast<std::size_t>(ci) * ns + si];
    const double target = need.target;
    std::vector<Particle> group;
    group.reserve(end - begin);
    for (auto i = begin; i < end; ++i) {
      const auto &parent = taken[i];
      if (parent.weight <= need.limit) {
        group.push_back(parent);
        continue;
      }
      const double ratio = std::floor(parent.weight / target);
      require(is_finite(ratio) && ratio >= 2 && ratio <= 1000000,
              "Weight split needs more than 1000000 children; reduce target_ppc or source weight");
      const auto number = static_cast<std::size_t>(ratio);
      require(birth_counter[ci] + number <= (std::uint64_t{1} << 32),
              "Weight split exhausts cell birth IDs");
      auto rng = Random::resample(physics.seed, parent.id, birth_counter[ci]);
      const auto start = group.size();
      for (std::size_t j = 0; j < number; ++j) {
        auto child = create_particle(ci, si, parent.x, parent.v, parent.weight / number);
        // Retain the parent's unfinished final kick, including a surface/source substep.
        child.end_kick = parent.end_kick;
        group.push_back(child);
      }
      for (std::size_t j = 0; j + 1 < number; j += 2) {
        const auto d = jitter(c, parent.x, w.jitter, rng);
        group[start + j].x = parent.x + d;
        group[start + j + 1].x = parent.x - d;
      }
      long double du = -potential_energy(field, parent, charge(parent)), dk = -particle_kinetic(parent, mass(parent));
      for (auto j = start; j < group.size(); ++j) {
        du += potential_energy(field, group[j], charge(group[j]));
        dk += particle_kinetic(group[j], mass(group[j]));
      }
      weight_potential_change += static_cast<double>(du);
      weight_kinetic_change += static_cast<double>(dk);
      ++weight_splits;
      weight_children += number;
    }
    if (need.merge && group.size() > static_cast<std::size_t>(w.max_ppc)) {
      // Surface events and new source particles can have different final-kick
      // durations. They may split, but never join a bulk merge in this step.
      std::vector<Particle> eligible;
      for (const auto &p : group) {
        if (p.end_kick == .5 * dt)
          eligible.push_back(p);
        else
          result.push_back(p);
      }
      if (eligible.size() > static_cast<std::size_t>(w.max_ppc)) {
        const auto &species = physics.species[si];
        const auto &width = widths[si];
        const double max_weight = std::min(need.limit, merged_weights[si]);
        std::vector<std::pair<V3, std::size_t>> keys;
        keys.reserve(eligible.size());
        for (std::size_t i = 0; i < eligible.size(); ++i)
          keys.emplace_back(velocity_bin(eligible[i].v, species, width), i);
        std::sort(keys.begin(), keys.end(), [&](const auto &a, const auto &b) {
          return a.first == b.first ? eligible[a.second].id < eligible[b.second].id
                                    : a.first < b.first;
        });
        group.clear();
        for (const auto &key : keys)
          group.push_back(eligible[key.second]);
        eligible.swap(group);
        std::vector<std::pair<std::size_t, std::size_t>> groups;
        for (std::size_t a = 0; a < eligible.size();) {
          auto b = a + 1;
          long double total = eligible[a].weight;
          const auto &key = keys[a].first;
          // Hysteresis: a merged child must not immediately require splitting.
          while (b < eligible.size() &&
                 keys[b].first == key &&
                 total + eligible[b].weight <= 2 * max_weight)
            total += eligible[b++].weight;
          groups.emplace_back(a, b);
          a = b;
        }
        for (const auto &[a, b] : groups) {
          // Each fixed bin is already in parent-ID order.
          if (b - a <= 2) {
            result.insert(result.end(), eligible.begin() + a, eligible.begin() + b);
            continue;
          }
          long double total = 0;
          std::array<long double, 3> x{}, v{}, variance{};
          long double du = 0, dk = 0;
          for (auto i = a; i < b; ++i) {
            const auto &p = eligible[i];
            total += p.weight;
            for (int d = 0; d < 3; ++d) {
              x[d] += static_cast<long double>(p.weight) * p.x[d];
              v[d] += static_cast<long double>(p.weight) * p.v[d];
            }
            du -= potential_energy(field, p, charge(p));
            dk -= particle_kinetic(p, mass(p));
          }
          V3 center{}, mean{}, delta{};
          for (int d = 0; d < 3; ++d) {
            center[d] = static_cast<double>(x[d] / total);
            mean[d] = static_cast<double>(v[d] / total);
          }
          for (auto i = a; i < b; ++i)
            for (int d = 0; d < 3; ++d) {
              const long double dv = static_cast<long double>(eligible[i].v[d]) - v[d] / total;
              variance[d] += eligible[i].weight * dv * dv;
            }
          require(birth_counter[ci] + 2 <= (std::uint64_t{1} << 32),
                  "Weight merge exhausts cell birth IDs");
          auto rng = Random::resample(physics.seed, eligible[a].id, birth_counter[ci]);
          for (int d = 0; d < 3; ++d)
            delta[d] =
                (rng.uniform() < .5 ? -1 : 1) * std::sqrt(static_cast<double>(variance[d] / total));
          const auto &key = keys[a].first;
          // Keep each fixed velocity bin's mass and first/second moments. This
          // prevents repeated cycles from diffusing particles between bins and
          // flattening Maxwellian tails. N_max is a trigger, not a hard cap.
          if (velocity_bin(mean + delta, species, width) != key ||
              velocity_bin(mean - delta, species, width) != key) {
            result.insert(result.end(), eligible.begin() + a, eligible.begin() + b);
            continue;
          }
          const auto offset = jitter(c, center, w.jitter, rng);
          // Nonrelativistic two-particle moment matching (Vranic et al. 2015,
          // doi:10.1016/j.cpc.2015.01.020), additionally retaining each diagonal variance.
          for (int sign : {-1, 1}) {
            auto p = create_particle(ci, si, center + sign * offset, mean + sign * delta,
                                     static_cast<double>(total / 2));
            p.end_kick = .5 * dt;
            du += potential_energy(field, p, charge(p));
            dk += particle_kinetic(p, mass(p));
            result.push_back(p);
          }
          ++weight_merges;
          weight_removed += b - a - 2;
          weight_potential_change += static_cast<double>(du);
          weight_kinetic_change += static_cast<double>(dk);
        }
      } else
        result.insert(result.end(), eligible.begin(), eligible.end());
    } else
      result.insert(result.end(), group.begin(), group.end());
    begin = end;
  }
  for (const auto &p : result) particles.push_back(p);
  weight_control_seconds = MPI_Wtime() - start;
  return changed;
}
} // namespace ps
