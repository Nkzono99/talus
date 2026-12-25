#include "talus/surface.hpp"
#include "talus/distributed.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <iomanip>
#include <set>
#include <type_traits>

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
// Assemble a node sum and gather only this rank's local nodes, including ghosts.
// Reuse the field's communication pattern; never change phi or the pusher E.
template <class F> std::vector<double> node_sum(const Field &field, F contribution,
                                               const std::vector<std::size_t> *stencil = nullptr) {
  Vec sum, local;
  PS_PETSC(VecDuplicate(field.phi, &sum));
  PS_PETSC(VecDuplicate(field.local_phi, &local));
  PS_PETSC(VecSet(sum, 0));
  const auto count = stencil ? stencil->size() : field.mesh.cells.size();
  for (std::size_t i = 0; i < count; ++i) {
    const auto ci = stencil ? (*stencil)[i] : i;
    const auto &c = field.mesh.cells[ci];
    const auto values = contribution(ci);
    if (std::all_of(values.begin(), values.end(), [](double x) { return x == 0; })) continue;
    PS_PETSC(VecSetValues(sum, 4, c.gid.data(), values.data(), ADD_VALUES));
  }
  PS_PETSC(VecAssemblyBegin(sum));
  PS_PETSC(VecAssemblyEnd(sum));
  PS_PETSC(VecScatterBegin(field.scatter, sum, local, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(field.scatter, sum, local, INSERT_VALUES, SCATTER_FORWARD));
  const double *data;
  PS_PETSC(VecGetArrayRead(local, &data));
  std::vector<double> result(data, data + field.mesh.nodes.size());
  PS_PETSC(VecRestoreArrayRead(local, &data));
  PS_PETSC(VecDestroy(&local));
  PS_PETSC(VecDestroy(&sum));
  return result;
}
}
SurfaceFields surface_fields(const Field &field, const ParticleSet &particles, bool filter,
                             const SurfaceFields *geometry) {
  const auto &mesh = field.mesh;
  SurfaceFields result;
  result.area = geometry ? geometry->area : node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    const auto &c = mesh.cells[ci];
    for (int f = 0; f < 4; ++f)
      if (c.material == 1 && observable_face(c, f))
        for (int i = 0; i < 4; ++i)
          if (i != f) a[i] += c.area(f) / 3;
    return a;
  });
  double background_density = 0;
  if (field.neutralizing_charge != 0) {
    double volume = 0;
    for (const auto &c : mesh.cells) volume += c.volume;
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
  }, geometry ? &geometry->stencil : nullptr);
  result.sigma = node_sum(field, [&](std::size_t ci) {
    std::array<double, 4> a{};
    for (const auto &face : particles.surface[ci])
      for (int i = 0; i < 4; ++i) a[i] += face[i];
    return a;
  }, geometry ? &geometry->stencil : nullptr);
  for (std::size_t i = 0; i < result.area.size(); ++i) {
    result.flux[i] = result.area[i] > 0 ? result.flux[i] / result.area[i] : 0;
    result.sigma[i] = result.area[i] > 0 ? result.sigma[i] / result.area[i] : 0;
  }
  if (!field.options.floating.empty()) {
    for (const auto &body : field.options.floating) result.body_tags.insert(body.first);
    result.body_area = geometry ? geometry->body_area : node_sum(field, [&](std::size_t ci) {
      std::array<double, 4> a{};
      const auto &c = mesh.cells[ci];
      for (int f = 0; f < 4; ++f) if (field.options.floating.count(c.boundary[f]))
        for (int i = 0; i < 4; ++i) if (i != f) a[i] += c.area(f) / 3;
      return a;
    });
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
      return a;
    }, geometry ? &geometry->stencil : nullptr);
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
    });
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
void SurfaceObservables::configure(const Mesh &mesh, std::size_t species) {
  options.validate();
  species_count = species;
  window_start = std::max(0., options.average_start);
  for (const auto &c : mesh.cells)
    for (int f = 0; f < 4; ++f)
      if (observable_face(c, f)) faces[surface_key(c, f)].species.resize(species);
}
void SurfaceObservables::record(const Cell &c, int face, int species, SurfaceEvent event, double q) {
  if (species_count == 0) return; // Unconfigured single-particle verification helpers.
  auto &ledger = faces.at(surface_key(c, face)).species.at(species);
  ++ledger.count[event];
  ++ledger.step_count[event];
  ledger.charge[event] += q;
  ledger.step_charge[event] += q;
}
void SurfaceObservables::begin_step() {
  for (auto &entry : faces)
    for (auto &s : entry.second.species) {
      s.step_count = {};
      s.step_charge = {};
    }
}
void SurfaceObservables::override_options(SurfaceOptions next, double time) {
  next.validate();
  if (next.average_start != options.average_start || next.reset_every != options.reset_every ||
      next.filter != options.filter) {
    // History cannot be reconstructed from a checkpoint. Keep all event ledgers,
    // but start fresh integrals at the later of restart and requested start.
    window_start = std::max(time, std::max(0., next.average_start));
    duration = 0;
    for (auto &entry : faces) {
      entry.second.integral = {};
      for (auto &s : entry.second.species) s.absorbed = s.emitted = 0;
    }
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
    duration = 0;
    for (auto &entry : faces) {
      entry.second.integral = {};
      for (auto &s : entry.second.species) s.absorbed = s.emitted = 0;
    }
  }
  const double overlap = std::min(dt, std::max(0., end - std::max(start, window_start)));
  duration += overlap;
  SurfaceFields values;
  if (averaging) values = surface_fields(field, p, options.filter);
  for (auto &entry : faces) {
    const int ci = static_cast<int>(entry.first / 4 - field.mesh.cell_offsets[field.mesh.rank]);
    const int face = entry.first % 4;
    if (averaging) {
      const auto current = face_fields(field, values, ci, face);
      for (int i = 0; i < 4; ++i) entry.second.integral[i] += overlap * current[i];
    }
    for (auto &s : entry.second.species) {
      s.absorbed += overlap / dt * s.step_charge[absorbed_event];
      s.emitted += overlap / dt * (s.step_charge[secondary_event] + s.step_charge[photo_event] +
                                  s.step_charge[thermal_event]);
    }
  }
}
void SurfaceObservables::redistribute(const Mesh &mesh, const std::vector<PetscInt> &cuts) {
  struct Wire {
    std::uint64_t key;
    std::size_t species;
    SpeciesLedger ledger;
    std::array<double, 4> integral;
    double lit_fraction;
  };
  static_assert(std::is_trivially_copyable_v<Wire>);
  std::vector<std::vector<Wire>> outgoing(mesh.size);
  for (const auto &e : faces) {
    const auto order = e.first / 4;
    const int rank = std::upper_bound(cuts.begin(), cuts.end(), order) - cuts.begin() - 1;
    for (std::size_t si = 0; si < species_count; ++si)
      outgoing[rank].push_back({e.first, si, e.second.species[si], e.second.integral, e.second.lit_fraction});
  }
  const auto receive = exchange_records(std::move(outgoing), mesh.comm);
  faces.clear();
  for (const auto &w : receive) {
    auto &face = faces[w.key];
    face.species.resize(species_count);
    face.species.at(w.species) = w.ledger;
    face.integral = w.integral;
    face.lit_fraction = w.lit_fraction;
  }
}
void SurfaceObservables::csv(const Mesh &mesh, std::ostream &out, int step, double time, bool header) const {
  std::set<int> local_tags;
  for (const auto &c : mesh.cells)
    for (int f = 0; f < 4; ++f)
      if (observable_face(c, f)) local_tags.insert(c.boundary[f]);
  std::vector<int> local(local_tags.begin(), local_tags.end()), counts(mesh.size), offsets(mesh.size);
  const int n = mpi_count(local.size());
  MPI_Allgather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, mesh.comm);
  int total = 0;
  for (int r = 0; r < mesh.size; ++r) { offsets[r] = total; total += counts[r]; }
  std::vector<int> all(total);
  MPI_Allgatherv(local.data(), n, MPI_INT, all.data(), counts.data(), offsets.data(), MPI_INT, mesh.comm);
  std::set<int> tags(all.begin(), all.end());
  if (header && mesh.rank == 0) {
    out << "step,time,tag,species,history_complete";
    for (const auto *name : surface_event_names)
      out << ',' << name << "_count," << name << "_charge," << name << "_count_total,"
          << name << "_charge_total";
    out << '\n';
  }
  for (int tag : tags) {
    const auto width = species_count * surface_event_count * 2;
    std::vector<std::uint64_t> count(width);
    std::vector<double> charge(width);
    for (const auto &e : faces) {
      const auto &c = mesh.cells.at(e.first / 4 - mesh.cell_offsets[mesh.rank]);
      if (c.boundary[e.first % 4] != tag) continue;
      for (std::size_t s = 0; s < species_count; ++s)
        for (int k = 0; k < surface_event_count; ++k) {
          const auto j = 2 * (s * surface_event_count + k);
          count[j] += e.second.species[s].step_count[k];
          count[j + 1] += e.second.species[s].count[k];
          charge[j] += e.second.species[s].step_charge[k];
          charge[j + 1] += e.second.species[s].charge[k];
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, count.data(), mpi_count(width), MPI_UINT64_T, MPI_SUM, mesh.comm);
    MPI_Allreduce(MPI_IN_PLACE, charge.data(), mpi_count(width), MPI_DOUBLE, MPI_SUM, mesh.comm);
    if (mesh.rank == 0)
      for (std::size_t s = 0; s < species_count; ++s) {
        out << std::setprecision(17) << step << ',' << time << ',' << tag << ',' << s << ','
            << history_complete;
        for (int k = 0; k < surface_event_count; ++k) {
          const auto j = 2 * (s * surface_event_count + k);
          out << ',' << count[j] << ',' << charge[j] << ',' << count[j + 1] << ',' << charge[j + 1];
        }
        out << '\n';
      }
  }
  if (mesh.rank == 0) { out.flush(); require(bool(out), "Surface CSV write failed"); }
}
} // namespace ps
