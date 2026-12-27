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
struct CellIndex {
  std::vector<std::size_t> offsets, indices;
  // Of the particles from first on.
  CellIndex(const std::vector<Particle> &particles, std::size_t cells, std::size_t first = 0)
      : offsets(cells + 1), indices(particles.size() - first) {
    // Contiguous input blocks and block-ordered prefixes retain the original
    // particle order within every cell, for any OpenMP team size/scheduling.
    const auto blocks = indices.size() > 128 ? static_cast<std::size_t>(thread_count()) : 1;
    std::vector<std::vector<std::size_t>> cursor(blocks);
    const auto part = [&](std::size_t block) { return first + indices.size() * block / blocks; };
    parallel_for(blocks, [&](std::size_t block) {
      auto &counts = cursor[block];
      counts.assign(cells, 0);
      const auto begin = part(block), end = part(block + 1);
      for (auto i = begin; i < end; ++i) {
        const auto cell = particles[i].cell;
        require(cell >= 0 && static_cast<std::size_t>(cell) < cells, "Invalid deposition cell");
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
      for (auto i = begin; i < end; ++i) indices[next[particles[i].cell]++] = i;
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
void ParticleSet::add_deposit(Field &field, std::size_t first, std::vector<double> *moments) const {
  auto &load = field.plasma_load;
  const auto ns = physics.species.size();
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::index);
  const auto accumulate = [&](std::size_t c, const Particle &p, FaceLoad &sum) {
    // Same geometry as mesh.cells[c], in a third of its size.
    const auto &cell = mesh.walk_cells[c];
    const auto w = cell.barycentric(p.x);
    // The tolerance is at least 1e-9; evaluate it only when that is exceeded.
    if (!(std::min({w[0], w[1], w[2], w[3]}) >= -1e-9))
      require(*std::min_element(w.begin(), w.end()) >= -cell.barycentric_tolerance(p.x, 1e-9),
              "Particle outside its owning cell during deposition");
    const double q = p.weight * charge(p);
    for (int i = 0; i < 4; ++i) sum[i] += q * w[i];
    if (moments) {
      auto *m = moments->data() + (c * ns + p.species) * 7;
      m[0] += p.weight;
      for (int d = 0; d < 3; ++d) {
        m[1 + d] += p.weight * p.v[d];
        m[4 + d] += p.weight * p.v[d] * p.v[d];
      }
    }
  };
  if (thread_count() == 1) {
    // Both branches add a cell's particles in storage order, so they agree to
    // the last bit; this one reads the particles once and in sequence.
    clock.enter(Phase::accumulate);
    if (!moments && ns <= 8 && vector_kernels()) {
      std::vector<double> charges;
      for (const auto &s : physics.species) charges.push_back(s.charge);
      deposit_particles(particles.data() + first, particles.size() - first, mesh, charges, load);
    } else for (auto i = first; i < particles.size(); ++i) {
      const auto &p = particles[i];
      require(p.cell >= 0 && static_cast<std::size_t>(p.cell) < mesh.cells.size(), "Invalid deposition cell");
      accumulate(p.cell, p, load[p.cell]);
    }
  } else {
    const CellIndex index(particles, mesh.cells.size(), first);
    clock.enter(Phase::accumulate);
    parallel_for(mesh.cells.size(), [&](std::size_t c) {
      FaceLoad sum = load[c];
      for (auto j = index.offsets[c]; j < index.offsets[c + 1]; ++j)
        accumulate(c, particles[index.indices[j]], sum);
      load[c] = sum;
    });
  }
  clock.enter(caller);
}
void ParticleSet::end_deposit(Field &field) const {
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::accumulate);
  auto &with_surface = field.cell_load;
  with_surface = field.plasma_load;
  for (int c : tagged_cells)
    for (const auto &f : surface[c])
      for (int i = 0; i < 4; ++i) with_surface[c][i] += f[i];
  field.add_cell_loads(with_surface);
  clock.enter(Phase::assemble);
  field.floating_charge = body_charges();
  field.assemble_load();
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
    auto &p = particles[i];
    p.v = boris_velocity(p.v, field.electric.at(p.cell), physics.magnetic, charge_mass(p), dt);
    require(is_finite(dot(p.v, p.v)), "Nonfinite particle velocity");
  });
}
void ParticleSet::sort_by_cell() {
  const PhaseScope scope(Phase::sort);
  const CellIndex index(particles, mesh.cells.size());
  // The buffer stays allocated: a fresh one costs more in page faults than the copy.
  drift_buffer.resize(particles.size());
  parallel_for(particles.size(), [&](std::size_t i) { drift_buffer[i] = particles[index.indices[i]]; });
  particles.swap(drift_buffer);
}
void ParticleSet::drift(double dt, bool prepared, const Field *field, std::size_t kick_count,
                        const std::function<void()> &at_rest) {
  require(mesh.walk_cells.size() == mesh.cells.size() + mesh.halo_home.size(), "Refresh walk cells after changing mesh topology");
  static_assert(std::is_trivially_copyable<Particle>::value, "Particle wire format must be POD");
  require(is_finite(dt) && dt > 0, "dt must be positive and finite");
  const PhaseScope scope(Phase::route);
  auto &clock = phase_clock();
  outgoing.connect(mesh.flight_targets, mesh.flight_sources, mesh.comm);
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
  require(kick_count <= particles.size() && (kick_count == 0 || field), "Invalid initial kick range");
  // Finish migration to the next surface event before assigning secondary IDs.
  // Each generation then consumes cell birth counters in parent-ID order,
  // independent of rank ownership, arrival order, and OpenMP scheduling.
  const bool ordered_births = std::any_of(physics.surfaces.begin(), physics.surfaces.end(),
      [](const auto &entry) { return entry.second.yield_max > 0; });
  struct Event { Flight particle; int face; };
  std::vector<Event> deferred;
  auto handle = [&](Flight p, int face, std::vector<Flight> &retry) {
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
        p.v = boris_velocity(p.v, p.segment_electric, physics.magnetic, charge_mass(p),
                             p.end_kick);
        retry_particle();
        return;
      }
    }
    if (face < 0) {
      release_wall();
      particles.push_back(p);
      return;
    }
    if (face >= 4) {
      outgoing.push(p, face - 4);
      ++migrations;
      if (p.wall_state >= 0) {
        static_assert(sizeof(ParticleWallState) <= sizeof(Flight), "A wall state travels in the place of a flight");
        Flight record;
        std::memcpy(static_cast<void *>(&record), &wall, sizeof(wall));
        outgoing.push(record, face - 4);
        release_wall();
      }
      return;
    }
    const auto &c = mesh.cells.at(p.cell);
    const int boundary = c.boundary[face];
    const auto hit_velocity = field
                                  ? boris_velocity(p.v, p.segment_electric, physics.magnetic,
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
        p.v = boris_velocity(p.v, p.segment_electric, physics.magnetic, charge_mass(p),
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
            p.v = boris_velocity(velocity, p.segment_electric, physics.magnetic,
                                 charge_mass(p), p.end_kick);
            p.v = p.v - dot(p.v, normal) * normal;
            wall.hop_velocity = boris_velocity(velocity, p.segment_electric,
                                            physics.magnetic, charge_mass(p), tau);
            // E sets the parabolic normal return. For B != 0 retain the
            // Boris tangent update, with the prescribed normal return u.
            if (dot(physics.magnetic, physics.magnetic) > 0)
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
    auto law = physics.surface(boundary);
    const bool sheath_plane = sheath && boundary == sheath->tag();
    // A particle that has just left the wall can be pulled back within the step. Its straight path
    // then meets the wall while it still moves away. A surface that may send it back must not see
    // that velocity: reflecting it would drive the particle into the wall. Nor may one that emits:
    // its secondaries would be born too early. The particle returns first.
    if (dot(hit_velocity, normal) < 0 &&
        (sheath_plane || (!physics.reservoir(boundary) && law.specular + law.diffuse + law.backscatter + law.yield_max > 0))) {
      leave_wall(hit_velocity);
      return;
    }
    const double hit_energy = .5 * mass(p) * dot(hit_velocity, hit_velocity);
    bool returned = false; // by the sheath above the plane, with its velocity along the normal reversed
    if (sheath_plane) {
      const double speed = dot(hit_velocity, normal);
      returned = sheath->returns(p.species, .5 * mass(p) * speed * speed, p.weight);
    }
    if (physics.reservoir(boundary) && !returned) {
      external_charge -= charge(p) * p.weight;
      external_energy -= hit_energy * p.weight;
      ++escaped;
      observables.record(c, face, p.species, escaped_event, charge(p) * p.weight);
      release_wall();
      return;
    }
    if (returned) {
      law = {};
      law.specular = 1;
    }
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
  auto route = [&](const Flight &p, int face, std::vector<Flight> &retry) {
    const bool hop_end = face < 0 && p.wall_state >= 0 &&
                         walls.at(p.wall_state).wall_mode == 1;
    if (ordered_births && ((face >= 0 && face < 4) || hop_end))
      deferred.push_back({p, face});
    else
      handle(p, face, retry);
  };
  // Trace a batch and sort out each particle while it is still in cache:
  // finished ones close up in place, migrants are queued, and only the sparse
  // surface events reach the ordered serial handler. Fixed input blocks keep
  // the order of all three independent of the OpenMP schedule.
  auto trace_batch = [&](auto &input, bool resident, auto &&prepare) {
    using Record = typename std::decay_t<decltype(input)>::value_type;
    struct Queue {
      NeighborExchange<Flight> *direct = nullptr; // of the only thread
      std::vector<std::pair<Flight, int>> records;
      std::size_t count = 0;
      void push(const Flight &flight, int destination) {
        ++count;
        if (direct) direct->push(flight, destination);
        else records.emplace_back(flight, destination);
      }
    };
    struct Block {
      std::size_t begin = 0, end = 0;
      std::vector<Event> events;
      Queue queue;
    };
    std::vector<Block> blocks(static_cast<std::size_t>(thread_count()));
    if (blocks.size() == 1) blocks[0].queue.direct = &outgoing;
    const bool vector = vector_kernels();
    clock.enter(Phase::trace);
    parallel_for(blocks.size(), [&](std::size_t b) {
      auto &block = blocks[b];
      auto &queue = block.queue;
      block.begin = block.end = input.size() * b / blocks.size();
      const auto end = input.size() * (b + 1) / blocks.size();
      // Short runs of particles stay in the first cache level from the kick to the
      // sorting out, and give the vector kernel its lanes.
      std::array<int, flight_block> origin, terminal;
      for (auto from = block.begin; from < end; from += flight_block) {
        const int n = static_cast<int>(std::min<std::size_t>(flight_block, end - from));
        for (int j = 0; j < n; ++j) origin[j] = input[from + j].cell;
        const Launch *launch = prepare(from, n);
        if (vector)
          trace_flights(&input[from], sizeof(input[from]), n, mesh, launch, terminal.data());
        else
          terminal.fill(flight_unfinished);
        for (int j = 0; j < n; ++j) {
          auto &p = input[from + j];
          // The field of the cell where this segment began.
          const auto flight = [&]() -> Flight {
            if constexpr (std::is_same<Record, Flight>::value) return p;
            else return {p, field ? field->electric.at(origin[j]) : V3{}};
          };
          const int face = terminal[j] == flight_unfinished ? trace_to_event(p, mesh, walls, vector) : terminal[j];
          if (face < 0) {
            if (block.end != from + j) input[block.end] = p;
            ++block.end;
          } else if (face >= 4)
            queue.push(flight(), face - 4);
          else
            block.events.push_back({flight(), face});
        }
      }
    }, 0);
    clock.enter(Phase::route);
    std::vector<std::size_t> first(blocks.size() + 1);
    first[0] = resident ? 0 : particles.size();
    for (std::size_t b = 0; b < blocks.size(); ++b)
      first[b + 1] = first[b] + (blocks[b].end - blocks[b].begin);
    if (resident && blocks.size() == 1)
      particles.resize(first.back());
    else {
      auto &kept = resident ? drift_buffer : particles;
      kept.resize(first.back());
      parallel_for(blocks.size(), [&](std::size_t b) {
        std::copy(input.begin() + blocks[b].begin, input.begin() + blocks[b].end, kept.begin() + first[b]);
      }, 0);
      if (resident) particles.swap(drift_buffer);
    }
    for (const auto &block : blocks) {
      for (const auto &record : block.queue.records) outgoing.push(record.first, record.second);
      migrations += block.queue.count;
    }
    std::vector<Flight> retry;
    for (const auto &block : blocks)
      for (const auto &event : block.events) route(event.particle, event.face, retry);
    return retry;
  };
  Launch launch;
  if (field && physics.species.size() <= launch.factor.size() && dot(physics.magnetic, physics.magnetic) == 0 &&
      vector_kernels()) {
    launch.electric = &field->electric;
    launch.dt = dt;
    launch.species = static_cast<int>(physics.species.size());
    for (std::size_t s = 0; s < physics.species.size(); ++s)
      launch.factor[s] = physics.species[s].charge / physics.species[s].mass * (.5 * dt);
  }
  // Follow the active flights until each has come to rest, is queued for another rank or
  // waits for its turn among the births.
  const auto settle = [&]() {
    while (!active.empty()) {
      if (walls.empty()) {
        active = trace_batch(active, false, [](std::size_t, int) -> const Launch * { return nullptr; });
        continue;
      }
      std::vector<int> terminal(active.size());
      clock.enter(Phase::trace);
      parallel_for(active.size(), [&](std::size_t i) {
        terminal[i] = trace_to_event(active[i], mesh, walls);
      });
      clock.enter(Phase::route);
      std::size_t completed = 0;
      for (std::size_t i = 0; i < terminal.size(); ++i)
        if (terminal[i] < 0 && (active[i].wall_state < 0 ||
            walls.at(active[i].wall_state).wall_mode != 1)) ++completed;
      particles.reserve(particles.size() + completed);
      std::vector<Flight> retry;
      for (std::size_t i = 0; i < active.size(); ++i)
        route(active[i], terminal[i], retry);
      active.swap(retry);
    }
  };
  // The flights in one message are those of the pushes, each wall state behind its flight.
  const auto unpack = [&]() {
    std::size_t flights = 0;
    for (std::size_t i = 0; i < active.size(); ++i) {
      if (flights != i) active[flights] = active[i];
      auto &p = active[flights++];
      if (p.wall_state < 0) continue;
      ParticleWallState wall;
      std::memcpy(&wall, &active.at(++i), sizeof(wall));
      p.wall_state = keep_wall(wall);
    }
    active.resize(flights);
  };
  active = trace_batch(particles, true, [&](std::size_t from, int n) -> const Launch * {
    if (launch.electric && from + n <= kick_count) return &launch; // the kernel starts them itself
    for (auto i = from; i < from + n; ++i) {
      auto &p = particles[i];
      if (!prepared || i < kick_count) {
        p.remaining = dt;
        p.crossings = 0;
        p.end_kick = 0;
        p.wall_state = -1;
      }
      // A prepared birth starts in its birth cell, like every resident.
      if (i < kick_count) {
        p.end_kick = .5 * dt;
        p.v = boris_velocity(p.v, field->electric.at(p.cell), physics.magnetic, charge_mass(p), .5 * dt);
      }
    }
    return nullptr;
  });
  settle();
  // Nearly every step has migrants, so the first exchange takes place without asking. Later ones
  // carry what the surfaces send on from there, until no rank has anything left.
  bool exchange = mesh.size > 1;
  for (;;) {
    if (exchange) {
      clock.enter(Phase::exchange);
      outgoing.start();
      if (at_rest) at_rest();
      outgoing.receive(active);
      clock.enter(Phase::route);
      unpack();
      settle();
      clock.enter(Phase::exchange);
      outgoing.complete();
      ++exchange_rounds;
    }
    int waiting[2]{!outgoing.empty(), !deferred.empty()};
    if (mesh.size > 1) {
      clock.enter(Phase::exchange);
      MPI_Allreduce(MPI_IN_PLACE, waiting, 2, MPI_INT, MPI_MAX, mesh.comm);
    }
    clock.enter(Phase::route);
    exchange = waiting[0];
    if (exchange) continue;
    if (!waiting[1]) break;
    std::sort(deferred.begin(), deferred.end(),
              [](const Event &a, const Event &b) { return a.particle.id < b.particle.id; });
    for (const auto &event : deferred)
      handle(event.particle, event.face, active);
    deferred.clear();
    settle();
  }
}
double ParticleSet::plasma_charge() const {
  double q = 0;
  for (const auto &p : particles)
    q += p.weight * charge(p);
  return global_sum(q, mesh.comm);
}
double ParticleSet::surface_charge_share() const {
  double q = 0;
  for (int c : tagged_cells)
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
  for (const auto &p : particles)
    k += .5 * mass(p) * p.weight * dot(p.v, p.v);
  return global_sum(k, mesh.comm);
}
std::uint64_t ParticleSet::count() const {
  std::uint64_t n = particles.size(), total = 0;
  MPI_Allreduce(&n, &total, 1, MPI_UINT64_T, MPI_SUM, mesh.comm);
  return total;
}
} // namespace ps
