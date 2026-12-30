#include "talus/particles.hpp"
#include "talus/parallel.hpp"
#include "talus/distributed.hpp"
#include "talus/phases.hpp"
#include "talus/particle_kernels.hpp"
#include <algorithm>
#include <cstring>
#include <numeric>
#include <type_traits>

namespace ps {
namespace {
// The particles from first on by cell, in storage order within each cell.
struct CellIndex {
  std::vector<std::uint32_t> offsets, indices;
  CellIndex(const ParticleStore &particles, std::size_t cells, std::size_t first = 0)
      : offsets(cells + 1), indices(particles.size() - first) {
    // Contiguous input blocks and block-ordered prefixes retain the original
    // particle order within every cell, for any OpenMP team size/scheduling.
    const auto *tag = particles.tag.data();
    const auto blocks = indices.size() > 128 ? static_cast<std::size_t>(thread_count()) : 1;
    std::vector<std::vector<std::uint32_t>> cursor(blocks);
    const auto part = [&](std::size_t block) { return first + indices.size() * block / blocks; };
    parallel_for(blocks, [&](std::size_t block) {
      auto &counts = cursor[block];
      counts.assign(cells, 0);
      const auto begin = part(block), end = part(block + 1);
      for (auto i = begin; i < end; ++i) {
        const auto cell = static_cast<std::size_t>(ParticleStore::cell_of(tag[i]));
        require(cell < cells, "Invalid deposition cell");
        ++counts[cell];
      }
    }, 0);
    for (std::size_t cell = 0; cell < cells; ++cell) {
      auto next = offsets[cell];
      for (auto &counts : cursor) {
        const auto count = counts[cell];
        counts[cell] = next;
        next += count;
      }
      offsets[cell + 1] = next;
    }
    parallel_for(blocks, [&](std::size_t block) {
      auto &next = cursor[block];
      const auto begin = part(block), end = part(block + 1);
      for (auto i = begin; i < end; ++i)
        indices[next[ParticleStore::cell_of(tag[i])]++] = static_cast<std::uint32_t>(i);
    }, 0);
  }
};
// Trace independently until a physical boundary, a remote rank or the end of
// the segment. Shared surface charge, particle IDs and ledgers are updated later
// on the initial thread, in input-particle order. A flight the vector kernel left
// underway may already be in a halo cell; every other one starts in an owned cell.
int trace_to_event(Particle &p, const Mesh &mesh,
                   const std::vector<ParticleWallState> &walls, bool underway = false) {
  const auto *wall = p.wall_state < 0 ? nullptr : &walls.at(p.wall_state);
  const auto owned = static_cast<int>(mesh.cells.size());
  if (p.remaining > 0)
    require(p.cell >= 0 && p.cell < (underway ? static_cast<int>(mesh.walk_cells.size()) : owned),
            "Invalid particle walk cell");
  // The owner of a halo cell receives the particle in the state it would have
  // had on arrival there, so the segments do not depend on the partition.
  const auto send_home = [&]() {
    const auto home = mesh.halo_home[p.cell - owned];
    p.cell = home.cell;
    return 4 + home.rank;
  };
  while (p.remaining > 0) {
    require(++p.crossings <= 100000,
            "Particle exceeded face-crossing budget; reduce dt or improve mesh quality");
    const auto &c = mesh.walk_cells[p.cell];
    require(c.material == 1, "Particle entered dielectric volume");
    const auto endpoint = p.x + p.remaining * p.v;
    const auto a = c.barycentric(p.x);
    auto b = c.slopes(p.v);
    for (int i = 0; i < 4; ++i) b[i] = a[i] + p.remaining * b[i];
    // The full tolerance is bounded by 8 eps (1 + 2 ||grad||_1 M),
    // M=max(|x|, |endpoint|, |origin|). The cached 64 eps bound also
    // covers the different rounding in the affine endpoint expression.
    double magnitude = 0;
    for (int d = 0; d < 3; ++d)
      magnitude = std::max({magnitude, std::abs(p.x[d]), std::abs(endpoint[d]), std::abs(c.x0[d])});
    const double bound = c.walk_error_scale * (1 + magnitude);
    const bool checked = c.walk_error_scale == 0 || !is_finite(bound) || bound >= .01;
    const double minimum = std::min(std::min(a[0], a[1]), std::min(a[2], a[3]));
    if (checked || !(minimum >= -1e-8))
      require(minimum >= -c.barycentric_tolerance(p.x, 1e-8), "Particle lost during cell walk");
    const double band = std::max(1e-12, bound);
    double exit_tolerance = 1e-12;
    int near = 0;
    for (int i = 0; i < 4; ++i) near |= std::abs(b[i]) <= band;
    if (checked || near) {
      // Near a face, retain the original coordinate expression and tolerance:
      // tangent/sliding paths and periodic ties must not become extra events.
      b = c.barycentric(endpoint);
      exit_tolerance = c.barycentric_tolerance(endpoint, 1e-12);
    }
    int face = -1;
    double fraction = 2;
    for (int i = 0; i < 4; ++i)
      if (b[i] < -exit_tolerance && a[i] - b[i] > 0) {
        // Projection roundoff must not turn a tangent hop/slide back into a
        // collision with the very plane that constrains it.
        if (wall && wall->wall_mode && c.boundary[i] > 0 && c.boundary[i] != 40 &&
            dot(c.outward(i), wall->wall_normal) > 1 - 1e-10 &&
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
      return p.cell < owned ? -1 : send_home();
    }
    // Surface events belong to the owner, which repeats this segment.
    if (p.cell >= owned && c.boundary[face] > 0 && c.boundary[face] != 40) {
      --p.crossings;
      return send_home();
    }
    require(fraction <= 1 + 1e-10, "Invalid face intersection");
    p.x = p.x + (std::clamp(fraction, 0., 1.) * p.remaining) * p.v;
    p.remaining *= std::max(0., 1 - fraction);
    if (c.boundary[face] > 0 && c.boundary[face] != 40)
      return face;
    if (c.shifted) p.x = p.x + c.neighbor_shift[face];
    const int rank = c.neighbor_rank[face];
    require(rank >= 0 && rank < mesh.size, "Missing cell neighbor");
    p.cell = c.neighbor_cell[face];
    if (rank != mesh.rank)
      return 4 + rank;
    require(p.cell >= 0 && static_cast<std::size_t>(p.cell) < mesh.walk_cells.size(),
            "Invalid local particle neighbor");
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
  Physics model;
  model.seed = seed;
  Species e, ion;
  e.name = "electron";
  e.ppc = ppc;
  e.density = density;
  ion = e;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = ion_mass;
  ion.temperature = {ion_temperature, ion_temperature, ion_temperature};
  model.species = {e, ion};
  initialize(std::move(model));
}
void ParticleSet::deposit(Field &field, std::vector<double> *moments) const {
  begin_deposit(field, moments);
  add_deposit(field, 0, moments);
  end_deposit(field);
}
void ParticleSet::begin_deposit(Field &field, std::vector<double> *moments) const {
  require(field.options.floating == physics.floating, "Particle/field floating configuration mismatch");
  require(mesh.walk_cells.size() >= mesh.cells.size(), "Refresh walk cells after changing mesh topology");
  const PhaseScope scope(Phase::accumulate);
  field.clear_load();
  if (moments) moments->assign(mesh.cells.size() * physics.species.size() * 7, 0);
}
namespace {
// Adds particle i, which is in cell c, to the load of the cell.
struct Accumulate {
  const ParticleSet &set;
  std::vector<double> *moments;
  std::vector<double> charges{};
  Accumulate(const ParticleSet &p, std::vector<double> *m) : set(p), moments(m) {
    for (const auto &s : set.physics.species) charges.push_back(s.charge);
  }
  void operator()(std::size_t c, std::size_t i, FaceLoad &sum) const {
    const auto &particles = set.particles;
    // Same geometry as mesh.cells[c], in a third of its size.
    const auto w = node_shares(set.mesh.walk_cells[c], particles.position(i));
    const auto species = static_cast<std::size_t>(particles.species(i));
    const double q = particles.weight[i] * charges[species];
    for (int k = 0; k < 4; ++k) sum[k] += q * w[k];
    if (moments) add_moments(particles.weight[i], particles.velocity(i), moments->data() + (c * charges.size() + species) * 7);
  }
};
} // namespace
void ParticleSet::add_deposit(Field &field, std::size_t first, std::vector<double> *moments) const {
  auto &load = field.plasma_load;
  const auto ns = physics.species.size();
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::index);
  const Accumulate accumulate(*this, moments);
  if (thread_count() == 1) {
    // Both branches add a cell's particles in storage order, so they agree to
    // the last bit; this one reads the particles once and in sequence.
    clock.enter(Phase::accumulate);
    if (!moments && ns <= 8 && vector_kernels()) deposit_particles(particles, first, mesh, accumulate.charges, load);
    else for (auto i = first; i < particles.size(); ++i) {
      const auto c = static_cast<std::size_t>(particles.cell(i));
      require(c < mesh.cells.size(), "Invalid deposition cell");
      accumulate(c, i, load[c]);
    }
  } else {
    const CellIndex index(particles, mesh.cells.size(), first);
    clock.enter(Phase::accumulate);
    parallel_for(mesh.cells.size(), [&](std::size_t c) {
      FaceLoad sum = load[c];
      for (auto j = index.offsets[c]; j < index.offsets[c + 1]; ++j) accumulate(c, index.indices[j], sum);
      load[c] = sum;
    });
  }
  clock.enter(caller);
}
void ParticleSet::deposit_again(Field &field, const std::vector<int> &cells, std::vector<double> *moments) const {
  const PhaseScope scope(Phase::accumulate);
  auto &load = field.plasma_load;
  const auto columns = physics.species.size() * 7;
  std::vector<unsigned char> again(mesh.cells.size());
  for (const int c : cells) {
    again[c] = 1;
    load[c] = {};
    if (moments) std::fill_n(moments->begin() + c * columns, columns, 0.);
  }
  const Accumulate accumulate(*this, moments);
  for (std::size_t i = 0; i < particles.size(); ++i)
    if (const int c = particles.cell(i); again[c]) accumulate(c, i, load[c]);
}
void ParticleSet::end_deposit(Field &field) const {
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::accumulate);
  auto &with_surface = field.tagged_load;
  with_surface.clear();
  for (int c : mesh.tagged_cells) {
    auto &load = with_surface.emplace_back(field.plasma_load[c]);
    for (const auto &f : surface[c])
      for (int i = 0; i < 4; ++i) load[i] += f[i];
  }
  field.add_cell_loads();
  field.floating_charge = body_charges();
  clock.enter(caller);
}
void ParticleSet::conduct(Field &field) {
  if (!field.conducted) return;
  for (const auto &[tag, charge] : field.conduct(surface))
    (tag ? floating_charge.at(tag) : electrode_charge) += charge;
  field.floating_charge = body_charges();
  conducted_charge = field.conducted_charge();
}
void ParticleSet::kick(const Field &field, double dt) {
  parallel_for(particles.size(), [&](std::size_t i) {
    const auto &s = physics.species.at(particles.species(i));
    const auto v = boris_velocity(particles.velocity(i), field.electric.at(particles.cell(i)), magnetic(), s.charge / s.mass, dt);
    require(is_finite(dot(v, v)), "Nonfinite particle velocity");
    particles.set_velocity(i, v);
  });
}
void ParticleSet::sort_by_cell() {
  const PhaseScope scope(Phase::sort);
  particles.arrange(CellIndex(particles, mesh.cells.size()).indices);
}
void ParticleSet::come_to_rest(const Particle &p) {
  crossings.at(p.cell) += std::max(0, p.crossings - 1);
  particles.push_back(p);
}
namespace {
// What a flight that is still under way takes along behind its record. The state comes last: without a wall it
// stays behind.
struct UnderWay {
  V3 segment_electric;
  double remaining;
  ParticleWallState wall;
};
static_assert(offsetof(UnderWay, wall) <= sizeof(Parcel) && sizeof(UnderWay) <= 2 * sizeof(Parcel),
              "A flight takes one more record, or two with the state of its wall");
} // namespace
void ParticleSet::send(const Flight &p, const ParticleWallState *wall, int rank) {
  std::array<Parcel, 3> records;
  const int more = wall ? 2 : p.remaining > 0 ? 1 : 0;
  require(more > 0 || p.remaining == 0, "A particle at rest has no time left");
  require(p.cell >= 0 && p.cell < (1 << ParticleStore::cell_bits), "Invalid particle cell");
  auto &first = records[0];
  first.x = p.x;
  first.v = p.v;
  first.weight = p.weight;
  first.tag = Parcel::make_tag(p.cell, p.species, p.crossings, more);
  first.record = {p.id, p.random_state, p.end_kick};
  if (more > 0) {
    const UnderWay rest{p.segment_electric, p.remaining, wall ? *wall : ParticleWallState{}};
    std::memcpy(static_cast<void *>(&records[1]), &rest, wall ? sizeof(rest) : offsetof(UnderWay, wall));
  }
  outgoing.push(records.data(), rank);
  ++migrations;
}
void ParticleSet::drift(double dt, const Field *field, Field *loaded, std::vector<double> *moments) {
  require(mesh.walk_cells.size() == mesh.cells.size() + mesh.halo_home.size(), "Refresh walk cells after changing mesh topology");
  require(is_finite(dt) && dt > 0, "dt must be positive and finite");
  require(field || !unfinished, "The closing kick of the last step needs a field");
  const PhaseScope scope(Phase::route);
  auto &clock = phase_clock();
  if (mesh.size > 1) outgoing.connect(mesh.flight_neighbors, mesh.comm);
  crossings.assign(mesh.cells.size(), 0);
  std::vector<ParticleWallState> walls;
  std::vector<int> free_walls;
  const auto keep_wall = [&](const ParticleWallState &wall) {
    if (free_walls.empty()) {
      walls.push_back(wall);
      peak_wall_records = std::max(peak_wall_records, walls.capacity());
      return mpi_count(walls.size() - 1);
    }
    const int slot = free_walls.back();
    free_walls.pop_back();
    walls[slot] = wall;
    return slot;
  };
  std::vector<Flight> active;
  // What a wall does to the particles that hit it, by its tag. Looked up once per step instead of once per hit.
  struct WallRule {
    int tag;
    bool sheath_plane, reservoir;
    SurfaceLaw law;
    Species secondary;
  };
  std::vector<WallRule> rules;
  SurfaceLaw mirror; // for what the sheath above its plane sends back
  mirror.specular = 1;
  const auto rule_of = [&](int tag) -> const WallRule & {
    for (const auto &rule : rules)
      if (rule.tag == tag) return rule;
    WallRule rule{tag, sheath && tag == sheath->tag(), physics.reservoir(tag), physics.surface(tag), {}};
    if (rule.law.yield_max > 0) rule.secondary = emission(rule.law.emitted_species, rule.law.secondary_temperature);
    rules.push_back(std::move(rule));
    return rules.back();
  };
  // Finish migration to the next surface event before assigning secondary IDs.
  // Each generation then consumes cell birth counters in parent-ID order,
  // independent of rank ownership, arrival order, and OpenMP scheduling.
  const bool ordered_births = std::any_of(physics.surfaces.begin(), physics.surfaces.end(),
      [](const auto &entry) { return entry.second.yield_max > 0; });
  struct Event { Flight particle; int face; };
  std::vector<Event> deferred;
  std::vector<std::pair<std::uint64_t, std::size_t>> turns; // the ID and the place of each of them
  const bool timed = !cell_seconds.empty();
  std::vector<int> busy; // the cells of the births and of the hits, which share the time until settle has ended
  // Moves p on, which the caller gives up.
  auto handle = [&](Flight &p, int face, std::vector<Flight> &retry) {
    auto wall = p.wall_state < 0 ? ParticleWallState{} : walls.at(p.wall_state);
    auto release_wall = [&]() {
      if (p.wall_state >= 0) free_walls.push_back(p.wall_state);
      p.wall_state = -1;
    };
    auto retry_particle = [&]() {
      if (p.wall_state < 0) p.wall_state = keep_wall(wall);
      else walls[p.wall_state] = wall;
      retry.push_back(p);
    };
    if (face < 0 && wall.wall_mode == 1) {
      // The cell walk has consumed this hop, including tangent cell/rank
      // crossings. Recover the incident endpoint velocity on the local face.
      p.remaining = wall.hop_tail;
      wall.hop_tail = 0;
      p.v = wall.hop_velocity;
      p.end_kick = p.remaining; // endpoint velocity needs no backward kick
      wall.wall_mode = 0;
      const auto &cell = mesh.cells.at(p.cell);
      const auto weights = cell.barycentric(p.x);
      for (int f = 0; f < 4; ++f)
        if (cell.boundary[f] > 0 && cell.boundary[f] != 40 &&
            dot(cell.outward(f), wall.wall_normal) > 1 - 1e-10 &&
            std::abs(weights[f]) <= cell.barycentric_tolerance(p.x, 1e-9)) {
          face = f;
          break;
        }
      if (face < 0) {
        // A finite face can end during a tangent hop. Resume free flight
        // from its endpoint; no fictitious surface event beyond that edge.
        p.segment_electric = field->electric.at(p.cell);
        p.end_kick = .5 * p.remaining;
        p.v = boris_velocity(p.v, p.segment_electric, magnetic(), charge_mass(p),
                             p.end_kick);
        retry_particle();
        return;
      }
    }
    if (face < 0) {
      release_wall();
      come_to_rest(p);
      return;
    }
    if (face >= 4) {
      send(p, p.wall_state < 0 ? nullptr : &wall, face - 4);
      release_wall();
      return;
    }
    const auto &c = mesh.cells.at(p.cell);
    if (timed) busy.push_back(p.cell);
    const int boundary = c.boundary[face];
    const auto hit_velocity = field
                                  ? boris_velocity(p.v, p.segment_electric, magnetic(),
                                                   charge_mass(p), p.end_kick - p.remaining)
                                  : p.v;
    // A different wall may interrupt a hop. Its event uses the elapsed hop
    // time, then restores the unspent part of the full timestep.
    p.remaining += wall.hop_tail;
    wall.hop_tail = 0;
    wall.wall_mode = 0;
    if (wall.last_hit_remaining >= 0 &&
        wall.last_hit_remaining - p.remaining <= 16 * std::numeric_limits<double>::epsilon() * dt)
      ++wall.zero_elapsed_hits;
    else
      wall.zero_elapsed_hits = 0;
    // Few hits lead out of an edge by themselves; from the eighth on the walls mirror, see below.
    require(wall.zero_elapsed_hits < 64,
            "Zero-elapsed surface re-hit loop after reflection; hop/slide invariant failed");
    wall.last_hit_remaining = p.remaining;
    const auto normal = c.outward(face);
    const auto previous_normal = wall.last_normal; // of the wall it touches too if no time has passed
    wall.last_normal = normal;
    // Leave the wall with this velocity. If the field brings the particle back within the step,
    // it hops along the wall until then; the shortest hops become a slide.
    auto leave_wall = [&](const V3 &velocity) {
      p.v = velocity;
      if (field) {
        p.segment_electric = field->electric.at(p.cell);
        p.end_kick = .5 * p.remaining;
        p.v = boris_velocity(p.v, p.segment_electric, magnetic(), charge_mass(p),
                             p.end_kick);
        if (dot(p.v, normal) > 0 && p.remaining > 0) {
          const double u = -dot(velocity, normal);
          const double acceleration = charge_mass(p) * dot(p.segment_electric, normal);
          const double tau = acceleration > 0 ? 2 * u / acceleration : 0;
          wall.wall_normal = normal;
          if (acceleration > 0 && u > 0 && tau >= 1e-6 * dt &&
              tau < p.remaining && wall.hops < 1000) {
            wall.hop_tail = p.remaining - tau;
            p.remaining = tau;
            p.end_kick = .5 * tau;
            p.v = boris_velocity(velocity, p.segment_electric, magnetic(),
                                 charge_mass(p), p.end_kick);
            p.v = p.v - dot(p.v, normal) * normal;
            wall.hop_velocity = boris_velocity(velocity, p.segment_electric,
                                            magnetic(), charge_mass(p), tau);
            // E sets the parabolic normal return. For B != 0 retain the
            // Boris tangent update, with the prescribed normal return u.
            if (dot(magnetic(), magnetic()) > 0)
              wall.hop_velocity = wall.hop_velocity + (u - dot(wall.hop_velocity, normal)) * normal;
            wall.wall_mode = 1;
            ++wall.hops;
            ++surface_hops;
          } else {
            const double vn = dot(p.v, normal);
            p.v = p.v - vn * normal;
            sliding_heat += .5 * mass(p) * p.weight * vn * vn;
            wall.wall_mode = 2;
            ++surface_slides;
          }
        }
      }
      retry_particle();
    };
    const auto &rule = rule_of(boundary);
    const bool sheath_plane = rule.sheath_plane;
    // A particle that has just left the wall can be pulled back within the step. Its straight path
    // then meets the wall while it still moves away. A surface that may send it back must not see
    // that velocity: reflecting it would drive the particle into the wall. Nor may one that emits:
    // its secondaries would be born too early. The particle returns first.
    if (dot(hit_velocity, normal) < 0 &&
        (sheath_plane || (!rule.reservoir && rule.law.specular + rule.law.diffuse + rule.law.backscatter + rule.law.yield_max > 0))) {
      leave_wall(hit_velocity);
      return;
    }
    const double hit_energy = .5 * mass(p) * dot(hit_velocity, hit_velocity);
    bool returned = false; // by the sheath above the plane, with its velocity along the normal reversed
    if (sheath_plane) {
      const double speed = dot(hit_velocity, normal);
      returned = sheath->returns(p.species, .5 * mass(p) * speed * speed, p.weight);
    }
    if (rule.reservoir && !returned) {
      external_charge -= charge(p) * p.weight;
      external_energy -= hit_energy * p.weight;
      ++escaped;
      observables.record(c, face, p.species, escaped_event, charge(p) * p.weight);
      release_wall();
      return;
    }
    const auto &law = returned ? mirror : rule.law;
    auto rng = Random::restore_particle(p.id, p.random_state);
    if (law.yield_max > 0) {
      const auto number = stochastic_count(
          law.secondary_yield(hit_energy) * p.weight / rule.secondary.macro_weight, rng);
      emit_electrons(p.cell, face, p.x, p.remaining, law.emitted_species, rule.secondary, number, rng,
                     field, retry);
    }
    const double draw = rng.uniform();
    if (draw < law.specular + law.diffuse + law.backscatter) {
      V3 velocity;
      if (draw < law.specular)
        velocity = hit_velocity - (2 * dot(hit_velocity, normal)) * normal;
      else if (draw < law.specular + law.diffuse)
        velocity = norm(hit_velocity) * cosine_direction(-1. * normal, rng);
      else
        velocity = -1. * hit_velocity;
      reflection_heat += law.energy_loss * hit_energy * p.weight;
      ++reflected;
      observables.record(c, face, p.species, reflected_event, charge(p) * p.weight);
      p.random_state = rng.state();
      // In the edge of two walls the law of each can send the particle into the other, for backscatter
      // for ever. After a few such hits the other wall mirrors it, which leads out of the edges of a box.
      if (wall.zero_elapsed_hits >= 8 && dot(velocity, previous_normal) > 0)
        velocity = velocity - (2 * dot(velocity, previous_normal)) * previous_normal;
      leave_wall(std::sqrt(1 - law.energy_loss) * velocity);
    } else {
      external_charge += surface_transfer(p.cell, face, p.x, charge(p) * p.weight);
      observables.record(c, face, p.species, absorbed_event, charge(p) * p.weight);
      if (boundary == 10 || boundary == 11)
        ++electrode_hits;
      else
        ++dielectric_hits;
      absorbed_energy += hit_energy * p.weight;
      release_wall();
    }
  };
  auto route = [&](Flight &p, int face, std::vector<Flight> &retry) {
    const bool hop_end = face < 0 && p.wall_state >= 0 &&
                         walls.at(p.wall_state).wall_mode == 1;
    if (ordered_births && ((face >= 0 && face < 4) || hop_end))
      deferred.push_back({p, face});
    else
      handle(p, face, retry);
  };
  // The particles at rest: the closing kick of the last step, the first one of this step, the way through the
  // mesh and the deposition, while a particle is in the cache. Those that stay close up in their order;
  // migrants are queued, and only the sparse surface events are left for the ordered serial handler.
  const auto push_residents = [&]() {
    struct Chunk {
      std::array<std::size_t, 2> kept{}; // begin and end of its particles, after they have closed up
      std::vector<Event> events;
      std::vector<std::pair<Flight, int>> migrants; // of several threads; a single one queues them itself
      std::vector<std::uint64_t> released;
    };
    const auto size = particles.size(), blocks = (size + sum_block - 1) / sum_block;
    std::vector<std::array<double, 2>> sums(blocks);
    std::vector<Chunk> chunks(static_cast<std::size_t>(thread_count()));
    const bool single = chunks.size() == 1;
    Push push(*this, field ? &field->electric : nullptr, dt, field && unfinished, crossings.data());
    push.shared = !single;
    // With several threads the charge follows later, cell by cell.
    auto *load = loaded && single ? loaded->plasma_load.data() : nullptr;
    auto *sampled = load && moments ? moments->data() : nullptr;
    clock.enter(Phase::trace);
    parallel_for(chunks.size(), [&](std::size_t c) {
      double since = clock_seconds();
      auto &chunk = chunks[c];
      auto &[begin, end] = chunk.kept;
      begin = end = std::min(size, blocks * c / chunks.size() * sum_block);
      const auto stop_at = std::min(size, blocks * (c + 1) / chunks.size() * sum_block);
      PushedBlock block;
      Flight p;
      for (auto from = begin; from < stop_at; from += flight_block) {
        const int count = static_cast<int>(std::min<std::size_t>(flight_block, stop_at - from));
        const int middle = particles.cell(from + count / 2);
        push_particles(push, from, count, block, sums[from / sum_block]);
        for (int s = 0; s < block.stopped; ++s) {
          const auto &stop = block.stops[s];
          const int i = stop.index;
          const auto tag = block.tag[i];
          for (int d = 0; d < 3; ++d) {
            p.x[d] = block.x[d][i];
            p.v[d] = block.v[d][i];
          }
          p.weight = block.weight[i];
          p.species = ParticleStore::species_of(tag);
          p.cell = stop.cell;
          p.crossings = stop.crossings;
          p.remaining = stop.remaining;
          const int face = stop.terminal == flight_unfinished ? trace_to_event(p, mesh, walls, push.vector) : stop.terminal;
          if (face < 0) {
            for (int d = 0; d < 3; ++d) block.x[d][i] = p.x[d];
            block.tag[i] = ParticleStore::with_cell(tag, p.cell);
            block.home[i] = p.cell;
            count_crossings(push, p.cell, p.crossings - 1);
            if (!load) continue;
            const double q = p.weight * charge(p);
            const auto w = node_shares(mesh.walk_cells[p.cell], p.x);
            for (int k = 0; k < 4; ++k) block.share[i][k] = q * w[k];
            continue;
          }
          const auto &record = particles.record(tag);
          p.id = record.id;
          p.random_state = record.random_state;
          if (field) {
            p.end_kick = .5 * dt;
            p.segment_electric = field->electric[ParticleStore::cell_of(tag)];
          }
          chunk.released.push_back(tag);
          if (face < 4) chunk.events.push_back({p, face});
          else if (single) send(p, nullptr, face - 4);
          else chunk.migrants.emplace_back(p, face - 4);
        }
        end += settle_particles(block, count, particles, end, load, sampled, physics.species.size());
        if (!timed) continue;
        // One reading of the clock and one cell for the block: more of them would cost more than they tell.
        const double now = clock_seconds(), share = (now - since) / chunks.size();
#ifdef _OPENMP
#pragma omp atomic
#endif
        cell_seconds[middle] += share;
        since = now;
      }
    }, 0);
    clock.enter(Phase::route);
    finished = {};
    for (const auto &sum : sums)
      for (int i = 0; i < 2; ++i) finished[i] += sum[i];
    unfinished = field != nullptr;
    particles.end_kick = field ? .5 * dt : 0;
    std::vector<std::array<std::size_t, 2>> kept;
    std::vector<Event> events;
    for (auto &chunk : chunks) {
      kept.push_back(chunk.kept);
      for (const auto tag : chunk.released) particles.release(tag);
      for (const auto &migrant : chunk.migrants) send(migrant.first, nullptr, migrant.second);
      if (events.empty()) events = std::move(chunk.events);
      else events.insert(events.end(), chunk.events.begin(), chunk.events.end());
    }
    particles.keep(kept);
    return events;
  };
  // Moves free flights on, each to its next event or to its rest: the births, what the walls have sent back, and
  // what arrives from other ranks.
  std::vector<int> terminal;
  const auto trace = [&](std::vector<Flight> &moved) {
    terminal.assign(moved.size(), flight_unfinished);
    const bool vector = vector_kernels();
    clock.enter(Phase::trace);
    parallel_for((moved.size() + flight_block - 1) / flight_block, [&](std::size_t block) {
      const auto from = block * flight_block, end = std::min(moved.size(), from + flight_block);
      if (vector) trace_flights(&moved[from], static_cast<int>(end - from), mesh, walls, &terminal[from]);
      for (auto i = from; i < end; ++i)
        if (terminal[i] == flight_unfinished) terminal[i] = trace_to_event(moved[i], mesh, walls, vector);
    }, 1);
    clock.enter(Phase::route);
  };
  // Follow the active flights until each has come to rest, is queued for another rank or
  // waits for its turn among the births. This began at `start` with what made them active.
  const auto settle = [&](double start) {
    std::vector<Flight> retry;
    while (!active.empty()) {
      trace(active);
      retry.clear();
      for (std::size_t i = 0; i < active.size(); ++i) route(active[i], terminal[i], retry);
      active.swap(retry);
    }
    const double share = (clock_seconds() - start) / std::max<std::size_t>(1, busy.size());
    for (const int cell : busy) cell_seconds.at(cell) += share;
    busy.clear();
  };
  // Most of what arrives is at rest. The others go on from here.
  const auto arrive = [&](const Parcel *records) {
    const auto &first = *records;
    const int cell = ParticleStore::cell_of(first.tag);
    if (first.more() == 0) {
      crossings.at(cell) += std::max(0, first.crossings() - 1);
      particles.push_back(first);
      return;
    }
    UnderWay rest;
    std::memcpy(static_cast<void *>(&rest), records + 1, first.more() == 2 ? sizeof(rest) : offsetof(UnderWay, wall));
    Flight p;
    p.id = first.record.id;
    p.random_state = first.record.random_state;
    p.x = first.x;
    p.v = first.v;
    p.weight = first.weight;
    p.remaining = rest.remaining;
    p.end_kick = first.record.end_kick;
    p.cell = cell;
    p.species = ParticleStore::species_of(first.tag);
    p.crossings = first.crossings();
    p.segment_electric = rest.segment_electric;
    if (first.more() == 2) p.wall_state = keep_wall(rest.wall);
    active.push_back(p);
  };
  auto events = push_residents();
  std::size_t deposited = thread_count() == 1 ? particles.size() : 0;
  const auto deposit_rest = [&]() {
    if (loaded) add_deposit(*loaded, deposited, moments);
    deposited = particles.size();
  };
  const double start = clock_seconds();
  if (timed)
    for (const auto &p : born) busy.push_back(p.cell);
  trace(born);
  for (std::size_t i = 0; i < born.size(); ++i) {
    if (terminal[i] >= 0 && terminal[i] < 4) events.push_back({born[i], terminal[i]});
    else handle(born[i], terminal[i], active);
  }
  born.clear();
  for (auto &event : events) route(event.particle, event.face, active);
  settle(start);
  if (mesh.size > 1) {
    clock.enter(Phase::exchange);
    outgoing.start();
    deposit_rest(); // of what is at rest by now, while the others come up
    outgoing.receive(arrive);
    clock.enter(Phase::route);
    settle(clock_seconds());
    clock.enter(Phase::exchange);
    outgoing.complete();
    clock.enter(Phase::route);
    ++exchange_rounds;
  }
  for (;;) {
    bool waiting = !deferred.empty(); // on any rank
    if (mesh.size > 1) {
      clock.enter(Phase::exchange);
      const auto left = outgoing.pass_on(waiting, arrive);
      clock.enter(Phase::route);
      if (left.flights > 0) {
        settle(clock_seconds());
        ++exchange_rounds;
        continue;
      }
      waiting = left.waiting;
    }
    if (!waiting) break;
    const double turn = clock_seconds();
    turns.clear();
    for (std::size_t i = 0; i < deferred.size(); ++i) turns.emplace_back(deferred[i].particle.id, i);
    std::sort(turns.begin(), turns.end());
    for (const auto &[id, i] : turns)
      handle(deferred[i].particle, deferred[i].face, active);
    deferred.clear();
    settle(turn);
  }
  deposit_rest();
}
double ParticleSet::plasma_charge() const {
  double q = 0;
  for (std::size_t i = 0; i < particles.size(); ++i)
    q += particles.weight[i] * physics.species[particles.species(i)].charge;
  for (const auto &p : born) q += p.weight * charge(p);
  return global_sum(q, mesh.comm);
}
double ParticleSet::surface_charge_share() const {
  double q = 0;
  for (int c : mesh.tagged_cells)
    for (const auto &f : surface[c])
      for (double v : f)
        q += v;
  for (const auto &body : floating_charge) q += body.second;
  return q + conducted_charge;
}
double ParticleSet::surface_charge() const { return global_sum(surface_charge_share(), mesh.comm); }
std::map<int, double> ParticleSet::body_charges() const {
  std::map<int, double> charges;
  if (floating_charge.empty()) return charges;
  std::vector<double> values;
  for (const auto &body : floating_charge) values.push_back(body.second);
  MPI_Allreduce(MPI_IN_PLACE, values.data(), mpi_count(values.size()), MPI_DOUBLE, MPI_SUM, mesh.comm);
  auto next = values.begin();
  for (const auto &body : floating_charge) charges[body.first] = *next++;
  return charges;
}
double ParticleSet::kinetic_energy() const {
  double k = 0;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const auto v = particles.velocity(i);
    k += .5 * physics.species[particles.species(i)].mass * particles.weight[i] * dot(v, v);
  }
  for (const auto &p : born) k += .5 * mass(p) * p.weight * dot(p.v, p.v);
  return global_sum(k, mesh.comm);
}
std::uint64_t ParticleSet::count() const {
  std::uint64_t n = particles.size() + born.size(), total = 0;
  MPI_Allreduce(&n, &total, 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
  return total;
}
} // namespace ps
