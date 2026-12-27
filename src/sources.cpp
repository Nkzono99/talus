#include "talus/phases.hpp"
#include "talus/parallel.hpp"
#include "talus/particle_kernels.hpp"
#include "talus/particles.hpp"
#include "talus/shadow.hpp"
#include <algorithm>

namespace ps {
namespace {
V3 face_position(const Cell &cell, int face, Random &rng) {
  const double a = std::sqrt(rng.uniform()), b = rng.uniform();
  const std::array<double, 3> weights{1 - a, a * (1 - b), a * b};
  V3 x{};
  int j = 0;
  for (int i = 0; i < 4; ++i)
    if (i != face)
      x = x + weights[j++] * cell.x[i];
  return x;
}
void prepare_birth(Particle &p, const Field *field, const V3 &magnetic, double charge_mass,
                   double remaining) {
  p.remaining = remaining;
  if (field) {
    p.end_kick = .5 * remaining;
    p.v = boris_velocity(p.v, field->electric.at(p.cell), magnetic, charge_mass, p.end_kick);
  }
}
} // namespace
void ParticleSet::configure(Physics model) {
  model.validate();
  long double local_volume = 0, volume_all = 0;
  double count = 0;
  std::map<int, double> areas;
  for (const auto &s : model.species)
    for (int tag : s.inflow_tags) areas.emplace(tag, 0.);
  for (const auto &law : model.surfaces) areas.emplace(law.first, 0.);
  for (const auto &body : model.floating) areas.emplace(body.first, 0.);
  for (const auto &c : mesh.cells)
    if (c.material == 1) {
      local_volume += c.volume;
      count += 1;
      for (int face = 0; face < 4; ++face) {
        const int tag = c.boundary[face];
        if (areas.count(tag)) areas[tag] += c.area(face);
      }
    }
  MPI_Allreduce(&local_volume, &volume_all, 1, MPI_LONG_DOUBLE, MPI_SUM, mesh.comm);
  const double volume = static_cast<double>(volume_all);
  count = global_sum(count, mesh.comm);
  require(volume > 0 && count > 0, "Particle model requires a plasma volume");
  for (auto &area : areas) area.second = global_sum(area.second, mesh.comm);
  for (auto &s : model.species) {
    if (s.macro_weight == 0)
      s.macro_weight = (s.density > 0 ? s.density : 1.) * volume / (count * std::max(1, s.ppc));
    for (int tag : s.inflow_tags)
      require(areas.at(tag) > 0,
              "Inflow tag is absent from plasma boundary");
  }
  for (const auto &entry : model.surfaces) {
    const auto &law = entry.second;
    if (law.photo_flux > 0 || law.thermal_flux > 0 || law.yield_max > 0)
      require(areas.at(entry.first) > 0,
              "Emission tag is absent from plasma boundary");
  }
  physics = std::move(model);
  floating_charge.clear();
  for (const auto &body : physics.floating)
    floating_charge[body.first] = mesh.rank == 0 ? body.second : 0.;
  configure_reservoirs();
  configure_weights();
  observables.configure(mesh, physics.species.size());
  configure_photo_shadowing(*this);
  sheath.reset();
  if (const int tag = physics.sheath_tag()) sheath = std::make_unique<OuterSheath>(*this, tag);
  refresh_mesh();
}
void ParticleSet::refresh_mesh() {
  tagged_cells.clear();
  inflow.clear();
  source_faces.clear();
  source_flux.clear();
  source_cells.clear();
  for (const auto &s : physics.species) inflow.push_back(s.inflow());
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    if (std::none_of(c.boundary.begin(), c.boundary.end(), [](int tag) { return tag > 0; })) continue;
    tagged_cells.push_back(static_cast<int>(ci));
    if (c.material != 1) continue;
    const auto first = source_faces.size();
    for (int face = 0; face < 4; ++face) {
      const int tag = c.boundary[face];
      if (tag <= 0 || tag == 40) continue;
      const auto enters = [&](const Species &s) {
        return std::find(s.inflow_tags.begin(), s.inflow_tags.end(), tag) != s.inflow_tags.end();
      };
      const auto law = physics.surface(tag);
      const bool emits = law.photo_flux != 0 || law.thermal_flux != 0;
      if (!emits && std::none_of(inflow.begin(), inflow.end(), enters)) continue;
      SourceFace source{c.id, static_cast<int>(ci), face, tag, c.area(face), -1. * c.outward(face)};
      for (const auto &s : inflow) source_flux.push_back(enters(s) ? incoming_flux(s, source.inward) : -1);
      if (emits) {
        const double magnitude = std::hypot(law.light_direction[0], law.light_direction[1], law.light_direction[2]);
        V3 incident{};
        if (magnitude > 0)
          for (int k = 0; k < 3; ++k) incident[k] = law.light_direction[k] / magnitude;
        const double light = magnitude == 0 ? 1 : std::max(0., dot(c.outward(face), incident));
        const double lit = observables.faces[observables.index(c, face)].lit_fraction;
        source.emission = {law.photo_flux * light * lit, law.thermal_flux};
      }
      source_faces.push_back(source);
    }
    if (source_faces.size() > first) source_cells.push_back(first);
  }
  source_cells.push_back(source_faces.size());
}
Particle ParticleSet::create_particle(int ci, int si, const V3 &x, const V3 &v, double weight) {
  const auto &s = physics.species.at(si);
  auto &counter = birth_counter.at(ci);
  require(counter < (std::uint64_t{1} << 32), "Cell exhausted its 32-bit particle birth counter");
  Particle p;
  p.id = (static_cast<std::uint64_t>(mesh.cells.at(ci).id) << 32) | counter++;
  p.random_state = Random::particle(physics.seed, p.id).state();
  p.cell = ci;
  p.species = si;
  p.x = x;
  p.v = v;
  p.weight = weight;
  return p;
}
void ParticleSet::initialize(Physics model) {
  require(particles.empty(), "Particle initialization requires an empty set");
  configure(std::move(model));
  const auto ns = physics.species.size();
  std::vector<std::vector<std::uint64_t>> counts(mesh.cells.size(), std::vector<std::uint64_t>(ns));
  std::vector<std::size_t> offsets(mesh.cells.size() + 1);
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    offsets[ci + 1] = offsets[ci];
    const auto &c = mesh.cells[ci];
    if (c.material != 1) continue;
    auto rng = Random::initial_count(physics.seed, c.id);
    // Common rounding preserves neutral pairs with equal expected counts.
    const double draw = rng.uniform();
    for (std::size_t si = 0; si < ns; ++si) {
      const auto &s = physics.species[si];
      if (s.ppc == 0 || s.density == 0) continue;
      double expected = physics.equal_weight ? s.density * c.volume / s.macro_weight : s.ppc;
      require(is_finite(expected) && expected >= 0 && expected < 1e8,
              "Excessive initial count per cell; increase -species_<k>_weight");
      const double nearest = std::round(expected);
      if (std::abs(expected - nearest) < 64 * std::numeric_limits<double>::epsilon() *
                                                  std::max(1., expected))
        expected = nearest;
      const auto base = static_cast<std::uint64_t>(expected);
      counts[ci][si] = base + (draw < expected - base);
      offsets[ci + 1] += counts[ci][si];
    }
    require(offsets[ci + 1] - offsets[ci] < (std::uint64_t{1} << 32),
            "Initial loading exhausts cell particle IDs");
  }
  particles.resize(offsets.back());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    if (c.material != 1)
      return;
    auto next = offsets[ci];
    const auto maximum = *std::max_element(counts[ci].begin(), counts[ci].end());
    for (std::uint64_t j = 0; j < maximum; ++j) {
      auto rng = Random::initial(physics.seed, c.id, j);
      std::array<double, 4> weights{};
      double sum = 0;
      for (auto &w : weights) {
        w = -std::log(rng.uniform());
        sum += w;
      }
      V3 x{};
      for (int i = 0; i < 4; ++i)
        x = x + (weights[i] / sum) * c.x[i];
      for (std::size_t si = 0; si < physics.species.size(); ++si) {
        const auto &s = physics.species[si];
        if (j >= counts[ci][si])
          continue;
        particles[next++] = create_particle(static_cast<int>(ci), static_cast<int>(si), x,
                                            maxwell_velocity(s, rng), physics.equal_weight
                                                ? s.macro_weight : s.density * c.volume / s.ppc);
      }
    }
  });
}
double ParticleSet::surface_transfer(int ci, int face, const V3 &x, double carried) {
  const auto &c = mesh.cells.at(ci);
  if (c.boundary[face] == 10 || c.boundary[face] == 11) {
    electrode_charge += carried;
    return 0;
  }
  const double charge = physics.surface_charging_factor * carried;
  const auto body = floating_charge.find(c.boundary[face]);
  if (body != floating_charge.end()) {
    body->second += charge;
    return charge - carried;
  }
  auto weights = c.barycentric(x);
  double sum = 0;
  for (int i = 0; i < 4; ++i) {
    weights[i] = i == face ? 0 : std::max(0., weights[i]);
    sum += weights[i];
  }
  require(sum > 0, "Invalid surface barycentric weights");
  for (int i = 0; i < 4; ++i)
    surface[ci][face][i] += charge * weights[i] / sum;
  return charge - carried;
}
void ParticleSet::emit_electrons(int ci, int face, const V3 &x, double remaining,
                                 double temperature, std::uint64_t number, Random &rng,
                                 const Field *field, std::vector<Flight> &created, SurfaceEvent kind) {
  if (number == 0)
    return;
  const auto &c = mesh.cells.at(ci);
  const auto law = physics.surface(c.boundary[face]);
  auto s = physics.species.at(law.emitted_species);
  s.temperature = {temperature, temperature, temperature};
  s.drift = {};
  const auto inward = -1. * c.outward(face);
  for (std::uint64_t i = 0; i < number; ++i) {
    auto p = create_particle(ci, law.emitted_species, x, incoming_velocity(s, inward, rng),
                             s.macro_weight);
    external_charge += surface_transfer(ci, face, x, -charge(p) * p.weight);
    emitted_energy += .5 * mass(p) * p.weight * dot(p.v, p.v);
    ++emitted;
    observables.record(c, face, law.emitted_species, kind, charge(p) * p.weight);
    prepare_birth(p, field, physics.magnetic, charge_mass(p), remaining);
    created.push_back({p, field ? field->electric.at(ci) : V3{}});
  }
}
void ParticleSet::inject_sources(const Field &field, double dt, std::uint64_t step, bool reverse_faces) {
  struct Birth {
    V3 x, v;
    double remaining;
    int species;
    SurfaceEvent kind;
    double charge = 0, energy = 0;
  };
  const auto ns = inflow.size();
  std::vector<std::vector<Birth>> births(source_faces.size());
  // Only face-local samples are produced by workers. Streams are keyed by
  // (seed, global cell ID, face, step), never by a worker or traversal ordinal.
  parallel_for(source_faces.size(), [&](std::size_t index) {
    const auto i = reverse_faces ? source_faces.size() - 1 - index : index;
    const auto &source = source_faces[i];
    const auto &c = mesh.cells[source.cell];
    const int face = source.face, tag = source.tag;
    const auto &inward = source.inward;
    auto rng = Random::source(physics.seed, source.cell_id, face, step);
    for (std::size_t si = 0; si < ns; ++si) {
      const auto &s = inflow[si];
      const double flux = source_flux[i * ns + si];
      if (flux < 0) continue;
      if (sheath && tag == sheath->tag() && sheath->supplies(static_cast<int>(si))) {
        const auto count = stochastic_count(sheath->inflow_flux(static_cast<int>(si)) * source.area * dt / s.macro_weight, rng);
        for (std::uint64_t j = 0; j < count; ++j) {
          const auto x = face_position(c, face, rng), v = sheath->inflow_velocity(static_cast<int>(si), inward, rng);
          const double remaining = dt * rng.uniform();
          births[i].push_back({x, v, remaining, static_cast<int>(si), injected_event});
        }
        continue;
      }
      const auto feedback = reservoir_feedback.find({tag, static_cast<int>(si)});
      const double scale = feedback == reservoir_feedback.end() ? 1 : std::exp(feedback->second.log_scale);
      const auto count = stochastic_count(scale * flux * source.area * dt / s.macro_weight, rng);
      for (std::uint64_t j = 0; j < count; ++j) {
        const auto x = face_position(c, face, rng), v = incoming_velocity(s, inward, rng);
        births[i].push_back({x, v, dt * rng.uniform(), static_cast<int>(si), injected_event});
      }
    }
    const auto entry = physics.surfaces.find(tag);
    if (entry == physics.surfaces.end()) return;
    const auto &law = entry->second;
    if (law.photo_flux == 0 && law.thermal_flux == 0) return;
    const auto &emitted_species = physics.species.at(law.emitted_species);
    const std::array<double, 2> temperature{law.photo_temperature, law.thermal_temperature};
    for (int kind = 0; kind < 2; ++kind) {
      const auto count = stochastic_count(source.emission[kind] * source.area * dt / emitted_species.macro_weight, rng);
      if (count == 0) continue;
      auto s = emitted_species;
      s.drift = {};
      s.temperature = {temperature[kind], temperature[kind], temperature[kind]};
      for (std::uint64_t j = 0; j < count; ++j) {
        const auto x = face_position(c, face, rng);
        const double remaining = dt * rng.uniform();
        const auto v = incoming_velocity(s, inward, rng);
        births[i].push_back({x, v, remaining, law.emitted_species, kind == 0 ? photo_event : thermal_event});
      }
    }
  }, 16);
  std::vector<std::size_t> offsets(source_faces.size() + 1, particles.size());
  for (std::size_t i = 0; i < source_faces.size(); ++i) {
    require(births[i].size() <= std::numeric_limits<std::size_t>::max() - offsets[i],
            "Source particle count overflow");
    offsets[i + 1] = offsets[i] + births[i].size();
  }
  particles.resize(offsets.back());
  // One worker owns all faces of a cell: ID counters and sheet/face ledgers
  // are disjoint. Destination prefixes preserve canonical particle order.
  parallel_for(source_cells.size() - 1, [&](std::size_t k) {
    for (auto i = source_cells[k]; i < source_cells[k + 1]; ++i) {
      const auto &source = source_faces[i];
      auto next = offsets[i];
      for (auto &birth : births[i]) {
        const auto &s = physics.species[birth.species];
        auto p = create_particle(source.cell, birth.species, birth.x, birth.v, s.macro_weight);
        birth.charge = charge(p) * p.weight;
        birth.energy = .5 * mass(p) * p.weight * dot(p.v, p.v);
        if (birth.kind != injected_event && !floating_charge.count(source.tag) && source.tag != 10 && source.tag != 11)
          surface_transfer(source.cell, source.face, birth.x, -charge(p) * p.weight);
        observables.record(mesh.cells[source.cell], source.face, birth.species, birth.kind, charge(p) * p.weight);
        prepare_birth(p, &field, physics.magnetic, charge_mass(p), birth.remaining);
        particles[next++] = p;
      }
    }
  });
  // Preserve the original addition order of cancellation-sensitive scalar
  // ledgers. This small birth-record stream does not revisit resident particles;
  // construction, RNG setup, face ledgers and Boris updates ran in parallel.
  for (std::size_t i = 0; i < source_faces.size(); ++i) {
    const auto tag = source_faces[i].tag;
    for (const auto &birth : births[i]) {
      if (birth.kind == injected_event) {
        external_charge += birth.charge;
        external_energy += birth.energy;
        ++injected;
      } else {
        if (tag == 10 || tag == 11) electrode_charge += -birth.charge;
        else {
          const double stored = physics.surface_charging_factor * -birth.charge;
          if (floating_charge.count(tag)) floating_charge.at(tag) += stored;
          external_charge += stored + birth.charge;
        }
        emitted_energy += birth.energy;
        ++emitted;
      }
    }
  }
}
void ParticleSet::advance(const Field &field, double dt, std::uint64_t step) { advance(field, dt, step, {}); }
void ParticleSet::advance_and_deposit(Field &field, double dt, std::uint64_t step, std::vector<double> *moments) {
  begin_deposit(field, moments);
  std::size_t deposited = 0;
  const auto deposit_new = [&]() {
    add_deposit(field, deposited, moments);
    deposited = particles.size();
  };
  // The control of the weights still changes the particles after the drift.
  if (physics.weights.due(step)) advance(field, dt, step, {});
  else advance(field, dt, step, deposit_new);
  deposit_new();
  end_deposit(field);
}
void ParticleSet::advance(const Field &field, double dt, std::uint64_t step, const std::function<void()> &at_rest) {
  require(is_finite(dt) && dt > 0, "Invalid timestep");
  const auto kick_count = particles.size();
  update_reservoirs(dt);
  observables.begin_step();
  {
    const PhaseScope scope(Phase::sources);
    inject_sources(field, dt, step);
  }
  drift(dt, true, &field, kick_count, at_rest);
  const PhaseScope scope(Phase::weights);
  control_weights(field, dt, step);
}
std::array<double, 2> ParticleSet::finish_step(const Field &field) {
  auto result = finish_step_share(field);
  MPI_Allreduce(MPI_IN_PLACE, result.data(), 2, MPI_DOUBLE, MPI_SUM, mesh.comm);
  return result;
}
std::array<double, 2> ParticleSet::finish_step_share(const Field &field) {
  const PhaseScope scope(Phase::kick);
  // Fixed blocks give the same reduction tree at every thread count. Return
  // values explicitly so callers cannot accidentally consume a stale cache
  // after loading a checkpoint, editing particles or repartitioning.
  constexpr std::size_t block_size = 2048;
  std::vector<std::array<double, 2>> sums((particles.size() + block_size - 1) / block_size);
  const bool vector = vector_kernels() && physics.species.size() <= 8 &&
                      dot(physics.magnetic, physics.magnetic) == 0;
  parallel_for(sums.size(), [&](std::size_t block) {
    auto &sum = sums[block];
    const auto end = std::min(particles.size(), (block + 1) * block_size);
    if (vector) {
      finish_particles(&particles[block * block_size], end - block * block_size, field.electric, physics.species, sum);
      return;
    }
    for (auto i = block * block_size; i < end; ++i) {
      auto &p = particles[i];
      require(p.remaining == 0, "Cannot finish a particle still in flight");
      p.v = boris_velocity(p.v, field.electric.at(p.cell), physics.magnetic, charge_mass(p),
                           p.end_kick);
      p.end_kick = 0;
      p.wall_state = -1;
      require(is_finite(dot(p.v, p.v)), "Nonfinite particle velocity");
      sum[0] += p.weight * charge(p);
      sum[1] += .5 * mass(p) * p.weight * dot(p.v, p.v);
    }
  }, 0);
  std::array<double, 2> result{};
  for (const auto &sum : sums)
    for (int i = 0; i < 2; ++i) result[i] += sum[i];
  return result;
}
} // namespace ps
