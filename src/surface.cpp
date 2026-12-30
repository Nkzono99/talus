#include "talus/surface.hpp"
#include "talus/distributed.hpp"
#include "talus/particles.hpp"
#include "talus/phases.hpp"
#include <algorithm>
#include <iomanip>
#include <set>

namespace ps {
void SurfaceOptions::validate() const {
  require(is_finite(average_start) && (average_start == -1 || average_start >= 0),
          "-surface_average_start must be -1 (disabled) or nonnegative");
  require(is_finite(reset_every) && reset_every >= 0,
          "-surface_average_reset_every must be nonnegative");
  require(reset_every == 0 || average_start >= 0,
          "-surface_average_reset_every requires -surface_average_start");
}
bool observable_face(const Cell &c, int face) {
  return (c.material == 1 && c.boundary[face] > 0 && c.boundary[face] != 40) ||
         valid_floating_tag(c.boundary[face]);
}
namespace {
// Sums over the cells around every local node, whichever ranks the cells are on.
template <class F> std::vector<double> node_sum(const Field &field, F contribution,
                                               const std::vector<std::size_t> *cells = nullptr) {
  std::vector<double> sum(field.mesh.nodes.size());
  const auto count = cells ? cells->size() : field.mesh.cells.size();
  for (std::size_t i = 0; i < count; ++i) {
    const auto ci = cells ? (*cells)[i] : i;
    const auto values = contribution(ci);
    for (int k = 0; k < 4; ++k) sum[field.first_image[field.mesh.cells[ci].node[k]]] += values[k];
  }
  field.add_shares(sum);
  return sum;
}
}
void SurfaceGeometry::find(const Field &field) {
  if (known) return;
  const auto &mesh = field.mesh;
  area = node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    const auto &c = mesh.cells[ci];
    for (int f = 0; f < 4; ++f)
      if (c.material == 1 && observable_face(c, f))
        for (int i = 0; i < 4; ++i)
          if (i != f) a[i] += c.area(f) / 3;
    return a;
  });
  const auto &bodies = field.options.floating;
  body_area.clear();
  if (!bodies.empty()) body_area = node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    const auto &c = mesh.cells[ci];
    for (int f = 0; f < 4; ++f) if (bodies.count(c.boundary[f]))
      for (int i = 0; i < 4; ++i) if (i != f) a[i] += c.area(f) / 3;
    return a;
  });
  cells.clear();
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &nodes = mesh.cells[ci].node;
    if (std::any_of(nodes.begin(), nodes.end(), [&](int node) { return area[node] > 0 || (!body_area.empty() && body_area[node] > 0); }))
      cells.push_back(ci);
  }
  known = true;
}
SurfaceFields surface_fields(const Field &field, const ParticleSet &particles, bool filter,
                             const SurfaceGeometry *geometry) {
  const auto &mesh = field.mesh;
  SurfaceGeometry own;
  if (!geometry) {
    own.find(field);
    geometry = &own;
  }
  SurfaceFields result;
  result.area = geometry->area;
  double background_density = 0;
  if (field.neutralizing_charge != 0) {
    double volume = 0;
    for (const auto &c : mesh.cells) volume += c.volume;
    const PhaseScope scope(Phase::assemble);
    background_density = field.neutralizing_charge / global_sum(volume, mesh.comm);
  }
  result.flux = node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    const auto &c = mesh.cells[ci];
    // Only residual rows on physical boundary nodes enter the diagnostic.
    // Include every incident volume cell, including ones without boundary faces.
    if (c.material == 1 && std::any_of(c.node.begin(), c.node.end(),
                                     [&](int node) { return result.area[node] > 0; }))
      for (int i = 0; i < 4; ++i)
        a[i] = -c.volume * dot(c.grad[i], field.electric[ci]) -
               field.plasma_load.at(ci)[i] - background_density * c.volume / 4;
    return a;
  }, &geometry->cells);
  result.sigma = node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    for (const auto &face : particles.surface[ci])
      for (int i = 0; i < 4; ++i) a[i] += face[i];
    return a;
  }, &geometry->cells);
  if (field.conducted) {
    const auto conducted = field.local_values(field.conducted);
    for (std::size_t i = 0; i < conducted.size(); ++i) result.sigma[i] += conducted[i];
  }
  for (std::size_t i = 0; i < result.area.size(); ++i) {
    result.flux[i] = result.area[i] > 0 ? result.flux[i] / result.area[i] : 0;
    result.sigma[i] = result.area[i] > 0 ? result.sigma[i] / result.area[i] : 0;
  }
  if (!field.options.floating.empty()) {
    for (const auto &body : field.options.floating) result.body_tags.insert(body.first);
    result.body_area = geometry->body_area;
    const auto external = field.external_electric();
    // The unmerged consistent flux includes dielectric contact. Subtract all
    // imposed loads so a nearby dielectric sheet is not counted as body charge.
    result.body_sigma = node_sum(field, [&](std::size_t ci) {
      std::array<double, 4> a{};
      const auto &c = mesh.cells[ci];
      if (std::none_of(c.node.begin(), c.node.end(),
                       [&](int node) { return result.body_area[node] > 0; })) return a;
      for (int i = 0; i < 4; ++i) {
        a[i] = -field.epsilon(c) * c.volume * dot(c.grad[i], field.electric[ci]) -
               field.plasma_load.at(ci)[i] - background_density * c.volume / 4;
        for (const auto &face : particles.surface[ci]) a[i] -= face[i];
      }
      // Where the body meets a wall, the residual also holds what an external field brings through the wall.
      if (!external.empty())
        for (int f = 0; f < 4; ++f)
          if (c.neighbor_rank[f] < 0 && c.boundary[f] > 0 && !field.options.floating.count(c.boundary[f]))
            for (int i = 0; i < 4; ++i) if (i != f) a[i] += c.area(f) / 3 * dot(external[ci], c.outward(f));
      return a;
    }, &geometry->cells);
    for (std::size_t i = 0; i < result.body_area.size(); ++i)
      result.body_sigma[i] = result.body_area[i] > 0 ? result.body_sigma[i] / result.body_area[i] : 0.;
  }
  result.filtered = result.flux;
  if (filter) {
    result.filtered = node_sum(field, [&](std::size_t ci) {
      std::array<double, 4> a{};
      const auto &c = mesh.cells[ci];
      for (int f = 0; f < 4; ++f)
        if (c.material == 1 && observable_face(c, f)) {
          double total = 0;
          for (int i = 0; i < 4; ++i)
            if (i != f) total += result.flux[c.node[i]];
          for (int i = 0; i < 4; ++i)
            if (i != f) a[i] += c.area(f) / 12 * (total + result.flux[c.node[i]]);
        }
      return a;
    }, &geometry->cells);
    for (std::size_t i = 0; i < result.area.size(); ++i)
      result.filtered[i] = result.area[i] > 0 ? result.filtered[i] / result.area[i] : 0;
  }
  return result;
}
std::array<double, 4> face_fields(const Field &field, const SurfaceFields &values, int ci, int face) {
  const auto &c = field.mesh.cells[ci];
  std::array<double, 4> result{0, -dot(field.electric[ci], c.outward(face)), 0, 0};
  for (int i = 0; i < 4; ++i)
    if (i != face) {
      result[0] += field.potential[c.node[i]] / 3;
      result[2] += values.flux[c.node[i]] / 3;
      result[3] += values.filtered[c.node[i]] / 3;
    }
  // The residual is assembled over the plasma; a buried part of a conductor touches none.
  if (c.material != 1) result[2] = result[3] = result[1];
  return result;
}
double face_sigma(const Mesh &mesh, const SurfaceFields &values, int ci, int face) {
  double result = 0;
  const auto &sigma = values.body_tags.count(mesh.cells[ci].boundary[face]) ? values.body_sigma : values.sigma;
  for (int i = 0; i < 4; ++i)
    if (i != face) result += sigma[mesh.cells[ci].node[i]] / 3;
  return result;
}
void SurfaceObservables::set_slots(const Mesh &mesh, PetscInt first) {
  geometry = {};
  first_cell = first;
  slots.assign(mesh.cells.size(), {-1, -1, -1, -1});
  for (std::size_t i = 0; i < faces.size(); ++i) slots.at(faces[i].cell)[faces[i].face] = static_cast<int>(i);
}
void SurfaceObservables::configure(const Mesh &mesh, std::size_t species) {
  options.validate();
  species_count = species;
  window_start = std::max(0., options.average_start);
  faces.clear();
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci)
    for (int f = 0; f < 4; ++f) {
      const auto &c = mesh.cells[ci];
      if (observable_face(c, f)) faces.push_back({surface_key(c, f), static_cast<int>(ci), f, c.boundary[f]});
    }
  mpi_count(faces.size());
  set_slots(mesh, mesh.cell_offsets[mesh.rank]);
  total.assign(faces.size() * species, {});
  step.assign(faces.size() * species, {});
  window.assign(faces.size() * species, {});
  touched.assign(faces.size(), 0);
  std::set<int> local;
  for (const auto &face : faces) local.insert(face.tag);
  tags = allgather_records(std::vector<int>(local.begin(), local.end()), mesh.comm);
  std::sort(tags.begin(), tags.end());
  tags.erase(std::unique(tags.begin(), tags.end()), tags.end());
}
std::size_t SurfaceObservables::index(const Cell &c, int face) const {
  const int slot = slots.at(c.order - first_cell).at(face);
  require(slot >= 0, "The face of a cell is not observable");
  return slot;
}
void SurfaceObservables::record(const Cell &c, int face, int species, SurfaceEvent event, double q) {
  if (species_count == 0) return; // Unconfigured single-particle verification helpers.
  require(species >= 0 && static_cast<std::size_t>(species) < species_count, "Invalid species of a surface event");
  const auto i = index(c, face), j = row(i, species);
  touched[i] = 1;
  auto &ledger = total[j];
  ++ledger.count[event];
  ledger.charge[event] += q;
  auto &present = step[j];
  ++present.count[event];
  present.charge[event] += q;
}
void SurfaceObservables::begin_step() {
  for (std::size_t i = 0; i < faces.size(); ++i)
    if (touched[i]) std::fill_n(step.begin() + row(i, 0), species_count, FaceEvents{});
  std::fill(touched.begin(), touched.end(), 0);
}
void SurfaceObservables::clear_window() {
  duration = 0;
  for (auto &face : faces) face.integral = {};
  std::fill(window.begin(), window.end(), FaceWindow{});
}
void SurfaceObservables::override_options(SurfaceOptions next, double time) {
  next.validate();
  if (next.average_start != options.average_start || next.reset_every != options.reset_every ||
      next.filter != options.filter) {
    // History cannot be reconstructed from a checkpoint. Keep all event ledgers,
    // but start fresh integrals at the later of restart and requested start.
    window_start = std::max(time, std::max(0., next.average_start));
    clear_window();
  }
  options = next;
}
void SurfaceObservables::sample(const Field &field, const ParticleSet &p, double end, double dt) {
  require(dt > 0 && end > last_time, "Surface samples must advance in time");
  last_time = end;
  const bool averaging = options.average_start >= 0;
  // The times are products with rounded steps: equal ones differ by a few units of their last place.
  const double round_off = 32 * std::numeric_limits<double>::epsilon() * end;
  if (averaging && end <= options.average_start + round_off) return;
  double start = averaging ? options.average_start : window_start;
  if (averaging && options.reset_every > 0) {
    // An exact reset endpoint closes the old window; the next step opens the new one.
    const double index = std::ceil((end - options.average_start - round_off) / options.reset_every) - 1;
    start += std::max(0., index) * options.reset_every;
  }
  if (start > window_start) {
    window_start = start;
    clear_window();
  }
  const double overlap = std::min(dt, std::max(0., end - std::max(start, window_start)));
  duration += overlap;
  if (averaging) {
    geometry.find(field);
    const auto values = surface_fields(field, p, options.filter, &geometry);
    for (auto &face : faces) {
      const auto current = face_fields(field, values, face.cell, face.face);
      for (int i = 0; i < 4; ++i) face.integral[i] += overlap * current[i];
    }
  }
  for (std::size_t i = 0; i < faces.size(); ++i) {
    if (!touched[i]) continue;
    for (auto j = row(i, 0); j < row(i + 1, 0); ++j) {
      const auto &charge = step[j].charge;
      window[j].absorbed += overlap / dt * charge[absorbed_event];
      window[j].emitted +=
          overlap / dt * (charge[secondary_event] + charge[photo_event] + charge[thermal_event]);
    }
  }
}
void SurfaceObservables::redistribute(const Mesh &mesh, const std::vector<PetscInt> &cuts) {
  struct Events {
    FaceEvents total, step;
    FaceWindow window;
  };
  // Old and new ownership are contiguous Morton intervals: records that arrive in the order of
  // their ranks are in the order of the keys again.
  std::vector<std::vector<FaceObservable>> outgoing(mesh.size);
  std::vector<std::vector<Events>> outgoing_events(mesh.size);
  for (std::size_t i = 0; i < faces.size(); ++i) {
    const auto order = static_cast<PetscInt>(faces[i].key / 4);
    const int rank = std::upper_bound(cuts.begin(), cuts.end(), order) - cuts.begin() - 1;
    outgoing[rank].push_back(faces[i]);
    for (auto j = row(i, 0); j < row(i + 1, 0); ++j)
      outgoing_events[rank].push_back({total[j], step[j], window[j]});
  }
  faces = exchange_records(std::move(outgoing), mesh.comm);
  const auto events = exchange_records(std::move(outgoing_events), mesh.comm);
  require(events.size() == faces.size() * species_count, "Lost surface events");
  for (auto &face : faces) face.cell = static_cast<int>(static_cast<PetscInt>(face.key / 4) - cuts[mesh.rank]);
  set_slots(mesh, cuts[mesh.rank]);
  total.resize(events.size());
  step.resize(events.size());
  window.resize(events.size());
  touched.assign(faces.size(), 1);
  for (std::size_t j = 0; j < events.size(); ++j) {
    total[j] = events[j].total;
    step[j] = events[j].step;
    window[j] = events[j].window;
  }
}
void SurfaceObservables::add_sums(double *sums) const {
  for (std::size_t i = 0; i < faces.size(); ++i) {
    const auto position = std::lower_bound(tags.begin(), tags.end(), faces[i].tag) - tags.begin();
    auto *out = sums + position * species_count * surface_event_count * 4;
    for (auto j = row(i, 0); j < row(i + 1, 0); ++j)
      for (int k = 0; k < surface_event_count; ++k, out += 4) {
        if (touched[i]) {
          out[0] += static_cast<double>(step[j].count[k]);
          out[1] += step[j].charge[k];
        }
        out[2] += static_cast<double>(total[j].count[k]);
        out[3] += total[j].charge[k];
      }
  }
}
void SurfaceObservables::csv_header(std::ostream &out) const {
  out << "step,time,tag,species,history_complete";
  for (const auto *name : surface_event_names)
    out << ',' << name << "_count," << name << "_charge," << name << "_count_total,"
        << name << "_charge_total";
  out << '\n';
}
void SurfaceObservables::csv(std::ostream &out, int step, double time, const double *sums) const {
  out << std::setprecision(17);
  for (int tag : tags)
    for (std::size_t s = 0; s < species_count; ++s) {
      out << step << ',' << time << ',' << tag << ',' << s << ',' << history_complete;
      for (int k = 0; k < surface_event_count; ++k, sums += 4)
        out << ',' << static_cast<std::uint64_t>(sums[0]) << ',' << sums[1] << ','
            << static_cast<std::uint64_t>(sums[2]) << ',' << sums[3];
      out << '\n';
    }
  require(bool(out), "Surface CSV write failed");
}
} // namespace ps
