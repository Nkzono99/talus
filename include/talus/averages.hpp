#pragma once
#include "field.hpp"
#include "surface.hpp"

namespace ps {
struct ParticleSet;
struct EmaOptions {
  double tau = 0, start = 0;
  int every = 1;
  void validate() const;
};
// Unnormalized exponential sums. Particle moments are (n,n*v,n*v^2),
// sampled at deposition (drift velocity, before the final Verlet kick).
struct ExponentialAverages {
  EmaOptions options;
  double weight = 0, last_time = 0, effective_start = 0, pending_time = 0;
  int origin_step = 0;
  std::size_t species_count = 0;
  std::vector<double> potential, cells, deposition;
  // One row of face_width() entries for each of SurfaceObservables::faces, in their order:
  // sigma, consistent E_n, absorbed[ns], emitted[ns].
  // Tail: pending absorbed[ns], emitted[ns], retained between updates/restarts.
  std::vector<double> faces;
  SurfaceGeometry surface_geometry; // static areas only; invalidated on repartition
  std::size_t cell_width() const { return 3 + 7 * species_count; }
  std::size_t face_width() const { return 2 + 4 * species_count; }
  bool enabled() const { return options.tau > 0; }
  bool due(int step, double time) const;
  void reset(const Mesh &, std::size_t species, EmaOptions, int step = 0, double time = 0);
  void override_options(const Mesh &, std::size_t species, EmaOptions, int step, double time);
  void sample(const Field &, const ParticleSet &, int step, double dt);
  // Before the surface observables, whose faces order the rows, are redistributed themselves.
  void redistribute(const Mesh &, const SurfaceObservables &, const std::vector<PetscInt> &cuts);
  std::vector<double> local_potential(const Field &) const;
  double corrected(double sum) const { return weight > 0 ? sum / weight : 0; }
  static double alpha(double interval, double tau);
  static void accumulate(double &sum, double input, double a);
  static double velocity(const double *moments, int axis);
  static double temperature(const double *moments, int axis, double mass);
};
void verify_averages(MPI_Comm, const std::string &directory);
} // namespace ps
