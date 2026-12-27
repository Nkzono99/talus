#include "talus/averages.hpp"
#include "talus/particles.hpp"
#include "talus/distributed.hpp"
#include "talus/parallel.hpp"
#include <algorithm>

namespace ps {
void EmaOptions::validate() const {
  require(is_finite(tau) && tau >= 0, "-ema_tau must be finite and nonnegative (0 disables EMA)");
  require(is_finite(start) && start >= 0, "-ema_start must be finite and nonnegative");
  require(every > 0, "-ema_every must be a positive integer");
}
double ExponentialAverages::alpha(double interval, double tau) {
  return -std::expm1(-interval / tau);
}
void ExponentialAverages::accumulate(double &sum, double input, double a) {
  sum = (1 - a) * sum + a * input;
}
double ExponentialAverages::velocity(const double *m, int d) {
  return m[0] > 0 ? m[1 + d] / m[0] : 0;
}
double ExponentialAverages::temperature(const double *m, int d, double mass) {
  const double u = velocity(m, d);
  return m[0] > 0 ? mass * std::max(0., m[4 + d] / m[0] - u * u) : 0;
}
bool ExponentialAverages::due(int step, double time) const {
  return enabled() && step > origin_step && (step - origin_step) % options.every == 0 &&
         time >= effective_start;
}
void ExponentialAverages::reset(const Mesh &m, std::size_t species, EmaOptions next,
                                int step, double time) {
  next.validate();
  *this = ExponentialAverages{};
  options = next;
  species_count = species;
  origin_step = step;
  effective_start = std::max(time, next.start);
  last_time = time;
  if (!enabled()) return;
  potential.resize(m.owned_nodes);
  cells.resize(m.cells.size() * cell_width());
  std::size_t count = 0;
  for (const auto &c : m.cells)
    for (int f = 0; f < 4; ++f) count += observable_face(c, f);
  faces.resize(count * face_width());
}
void ExponentialAverages::override_options(const Mesh &m, std::size_t species, EmaOptions next,
                                           int step, double time) {
  next.validate();
  if (next.tau != options.tau || next.start != options.start || next.every != options.every)
    reset(m, species, next, step, time);
}
void ExponentialAverages::sample(const Field &field, const ParticleSet &p, int step, double dt) {
  const double time = step * dt;
  if (!enabled() || step <= origin_step || time < effective_start) return;
  const auto ns = species_count;
  const auto &surface = p.observables;
  require(faces.size() == surface.faces.size() * face_width(), "EMA face rows do not match the surface");
  // Integrate every step's signed particle charges, even on skipped field samples.
  for (std::size_t i = 0; i < surface.faces.size(); ++i) {
    if (!surface.touched[i]) continue;
    auto *row = &faces[i * face_width()];
    for (std::size_t s = 0; s < ns; ++s) {
      const auto &charge = surface.step[surface.row(i, s)].charge;
      row[2 + 2 * ns + s] += charge[absorbed_event];
      row[2 + 3 * ns + s] += charge[secondary_event] + charge[photo_event] + charge[thermal_event];
    }
  }
  pending_time += dt;
  if (!due(step, time)) return;
  const double a = alpha(options.every * dt, options.tau);
  require(a > 0 && a <= 1, "EMA alpha underflow; reduce -ema_tau or increase -ema_every");
  require(deposition.size() == field.mesh.cells.size() * 7 * ns,
          "EMA sample requires particle moments from this step's deposition");
  // Consistent flux is an unfiltered residual diagnostic, evaluated only here. It comes first: all ranks meet in it,
  // and the work on the cells that follows is not the same for all.
  const bool cached = surface_geometry.area.size() == field.mesh.nodes.size();
  const auto values = surface_fields(field, p, false, cached ? &surface_geometry : nullptr);
  const double *phi;
  PS_PETSC(VecGetArrayRead(field.phi, &phi));
  for (std::size_t i = 0; i < potential.size(); ++i) accumulate(potential[i], phi[i], a);
  PS_PETSC(VecRestoreArrayRead(field.phi, &phi));
  parallel_for(field.mesh.cells.size(), [&](std::size_t ci) {
    auto *row = cells.data() + ci * cell_width();
    for (int d = 0; d < 3; ++d) accumulate(row[d], field.electric[ci][d], a);
    const auto &cell = field.mesh.cells[ci];
    if (cell.material != 1) return; // no particles
    for (std::size_t j = 0; j < 7 * ns; ++j) accumulate(row[3 + j], deposition[ci * 7 * ns + j] / cell.volume, a);
  });
  if (!cached) {
    surface_geometry.area = values.area;
    surface_geometry.body_area = values.body_area;
    for (std::size_t ci = 0; ci < field.mesh.cells.size(); ++ci)
      if (std::any_of(field.mesh.cells[ci].node.begin(), field.mesh.cells[ci].node.end(),
          [&](int node) { return values.area[node] > 0 ||
              (!values.body_area.empty() && values.body_area[node] > 0); }))
        surface_geometry.stencil.push_back(ci);
  }
  for (std::size_t i = 0; i < surface.faces.size(); ++i) {
    const int ci = surface.faces[i].cell, face = surface.faces[i].face;
    auto *row = &faces[i * face_width()];
    accumulate(row[0], face_sigma(field.mesh, values, ci, face), a);
    accumulate(row[1], face_fields(field, values, ci, face)[2], a);
    const double normalization = pending_time * field.mesh.cells[ci].area(face);
    for (std::size_t j = 0; j < 2 * ns; ++j) {
      accumulate(row[2 + j], row[2 + 2 * ns + j] / normalization, a);
      row[2 + 2 * ns + j] = 0;
    }
  }
  accumulate(weight, 1, a);
  last_time = time;
  pending_time = 0;
}
std::vector<double> ExponentialAverages::local_potential(const Field &field) const {
  Vec global, local;
  PS_PETSC(VecDuplicate(field.phi, &global));
  PS_PETSC(VecDuplicate(field.local_phi, &local));
  double *data;
  PS_PETSC(VecGetArray(global, &data));
  for (std::size_t i = 0; i < potential.size(); ++i) data[i] = corrected(potential[i]);
  PS_PETSC(VecRestoreArray(global, &data));
  PS_PETSC(VecScatterBegin(field.scatter, global, local, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(field.scatter, global, local, INSERT_VALUES, SCATTER_FORWARD));
  const double *values;
  PS_PETSC(VecGetArrayRead(local, &values));
  std::vector<double> result(values, values + field.mesh.nodes.size());
  PS_PETSC(VecRestoreArrayRead(local, &values));
  PS_PETSC(VecDestroy(&local));
  PS_PETSC(VecDestroy(&global));
  return result;
}
void ExponentialAverages::redistribute(const Mesh &m, const SurfaceObservables &surface,
                                       const std::vector<PetscInt> &cuts) {
  if (!enabled()) return;
  // Old and new ownership are contiguous Morton intervals. Alltoallv concatenates
  // source ranks in order, preserving row order without floating point reductions.
  const auto redistribute_rows = [&](std::vector<double> &rows, std::size_t width, auto &&order) {
    std::vector<std::vector<double>> buckets(m.size);
    for (std::size_t i = 0; i < rows.size() / width; ++i) {
      const auto rank = std::upper_bound(cuts.begin(), cuts.end(), order(i)) - cuts.begin() - 1;
      buckets[rank].insert(buckets[rank].end(), rows.begin() + i * width, rows.begin() + (i + 1) * width);
    }
    rows = exchange_records(std::move(buckets), m.comm);
  };
  redistribute_rows(cells, cell_width(), [&](std::size_t i) { return m.cell_offsets[m.rank] + static_cast<PetscInt>(i); });
  require(cells.size() == (cuts[m.rank + 1] - cuts[m.rank]) * cell_width(), "Lost EMA cells");
  redistribute_rows(faces, face_width(), [&](std::size_t i) { return static_cast<PetscInt>(surface.faces[i].key / 4); });
  deposition.clear(); // workspace, never history; node ownership is unchanged
  surface_geometry = {};
}
} // namespace ps
