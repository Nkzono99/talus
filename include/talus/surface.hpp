#pragma once
#include "field.hpp"
#include <map>
#include <ostream>
#include <set>

namespace ps {
struct ParticleSet;
enum SurfaceEvent { absorbed_event, reflected_event, secondary_event, photo_event,
                    thermal_event, escaped_event, injected_event, surface_event_count };
inline constexpr const char *surface_event_names[] = {
    "absorbed", "reflected", "secondary", "photo", "thermal", "escaped", "injected"};
struct SurfaceOptions {
  double average_start = -1, reset_every = 0;
  bool filter = false;
  void validate() const;
};
struct SpeciesLedger {
  std::array<std::uint64_t, surface_event_count> count{}, step_count{};
  std::array<double, surface_event_count> charge{}, step_charge{};
  double absorbed = 0, emitted = 0; // signed particle charge in the active window
};
struct FaceObservable {
  double lit_fraction = 1; // static geometric visibility; recalculated on configure/restart
  std::vector<SpeciesLedger> species;
  std::array<double, 4> integral{}; // phi, raw E_n, lumped E_n, filtered E_n
};
struct SurfaceFields {
  std::vector<double> area, flux, filtered, sigma;
  std::vector<double> body_area, body_sigma;
  std::set<int> body_tags;
  std::vector<std::size_t> stencil; // optional cached support of physical boundary nodes
};
// The key uses Morton cell order, unchanged by MPI repartition, then local face.
inline std::uint64_t surface_key(const Cell &c, int face) {
  return 4 * static_cast<std::uint64_t>(c.order) + face;
}
bool observable_face(const Cell &, int face);
SurfaceFields surface_fields(const Field &, const ParticleSet &, bool filter,
                             const SurfaceFields *geometry = nullptr);
std::array<double, 4> face_fields(const Field &, const SurfaceFields &, int cell, int face);
double face_sigma(const Mesh &, const SurfaceFields &, int cell, int face);
struct SurfaceObservables {
  SurfaceOptions options;
  std::map<std::uint64_t, FaceObservable> faces;
  std::size_t species_count = 0;
  double window_start = 0, duration = 0, last_time = 0;
  bool history_complete = true;
  void configure(const Mesh &, std::size_t species);
  void record(const Cell &, int face, int species, SurfaceEvent, double charge);
  void begin_step();
  void override_options(SurfaceOptions, double restart_time);
  void sample(const Field &, const ParticleSet &, double end, double dt);
  void redistribute(const Mesh &, const std::vector<PetscInt> &cuts);
  void csv(const Mesh &, std::ostream &, int step, double time, bool header = false) const;
};
void verify_observables(MPI_Comm, const std::string &directory);
} // namespace ps
