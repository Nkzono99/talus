#pragma once
#include "field.hpp"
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
// The events of one species on one face.
struct FaceEvents {
  std::array<std::uint64_t, surface_event_count> count{};
  std::array<double, surface_event_count> charge{}; // of the particles, signed
};
// The signed charge of the particles of one species that one face absorbed and emitted in the active window.
struct FaceWindow {
  double absorbed = 0, emitted = 0;
};
// An observable face of a cell of this rank.
struct FaceObservable {
  std::uint64_t key = 0;            // surface_key
  int cell = 0, face = 0, tag = 0;  // local numbers, and the tag of the boundary
  double lit_fraction = 1;          // static geometric visibility; recalculated on configure/restart
  std::array<double, 4> integral{}; // phi, raw E_n, lumped E_n, filtered E_n
};
struct SurfaceFields {
  std::vector<double> area, flux, filtered, sigma;
  std::vector<double> body_area, body_sigma;
  std::set<int> body_tags;
};
// What surface_fields needs of the mesh alone. Whoever asks for the fields again and again keeps it, until the
// cells move between the ranks.
struct SurfaceGeometry {
  bool known = false;
  std::vector<double> area, body_area; // by node
  std::vector<std::size_t> cells;      // those with a node on a surface
  void find(const Field &);            // Collective, unless it is known
};
// The key uses Morton cell order, unchanged by MPI repartition, then local face.
inline std::uint64_t surface_key(const Cell &c, int face) {
  return 4 * static_cast<std::uint64_t>(c.order) + face;
}
bool observable_face(const Cell &, int face);
SurfaceFields surface_fields(const Field &, const ParticleSet &, bool filter,
                             const SurfaceGeometry *geometry = nullptr);
std::array<double, 4> face_fields(const Field &, const SurfaceFields &, int cell, int face);
double face_sigma(const Mesh &, const SurfaceFields &, int cell, int face);
struct SurfaceObservables {
  SurfaceOptions options;
  std::vector<FaceObservable> faces; // in the order of their keys
  // The species of a face follow each other: entry row(face, species).
  std::vector<FaceEvents> total, step; // since the start of the run, and in the present step
  std::vector<FaceWindow> window;
  std::vector<unsigned char> touched; // the faces with events in the present step; step is zero on the others
  std::vector<int> tags;              // of the faces of all ranks, ascending
  std::size_t species_count = 0;
  double window_start = 0, duration = 0, last_time = 0;
  bool history_complete = true;
  void configure(const Mesh &, std::size_t species); // Collective
  std::size_t index(const Cell &, int face) const;   // of an observable face, in faces
  std::size_t row(std::size_t face, std::size_t species) const { return face * species_count + species; }
  void record(const Cell &, int face, int species, SurfaceEvent, double charge);
  void begin_step();
  void override_options(SurfaceOptions, double restart_time);
  void sample(const Field &, const ParticleSet &, double end, double dt);
  void redistribute(const Mesh &, const std::vector<PetscInt> &cuts);
  // The rows of surface.csv hold sums over the faces of a tag. Counts stay exact as doubles below 2^53.
  std::size_t sum_count() const { return tags.size() * species_count * surface_event_count * 4; }
  void add_sums(double *sums) const; // the shares of this rank
  void csv_header(std::ostream &) const;
  void csv(std::ostream &, int step, double time, const double *sums) const;

private:
  void set_slots(const Mesh &, PetscInt first);
  void clear_window();
  SurfaceGeometry geometry;              // for the window averages
  PetscInt first_cell = 0;               // Morton number of the first local cell
  std::vector<std::array<int, 4>> slots; // by cell: the index of each face, or -1
};
void verify_observables(MPI_Comm, const std::string &directory);
} // namespace ps
