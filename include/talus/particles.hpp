#pragma once
#include "field.hpp"
#include "models.hpp"
#include "surface.hpp"
#include "averages.hpp"
#include "distributed.hpp"
#include "flight_exchange.hpp"
#include "outer_sheath.hpp"
#include "particle_store.hpp"

namespace ps {
static_assert(most_species == 1 << ParticleStore::species_bits, "A tag has room for every species");
// A particle between two surface events or ranks also carries the electric field
// of the cell where its segment began, which its end velocity depends on.
struct Flight : Particle {
  V3 segment_electric{};
  Flight() = default;
  Flight(const Particle &p, const V3 &electric) : Particle(p), segment_electric(electric) {}
};
struct ParticleWallState {
  // Only reflecting particles need this state; it travels separately on migration.
  V3 wall_normal{}, hop_velocity{}, last_normal{};
  double hop_tail = 0, last_hit_remaining = -1;
  int wall_mode = 0, hops = 0, zero_elapsed_hits = 0; // 0 flight, 1 hop, 2 slide
};
using FaceLoad = std::array<double, 4>;
using CellSurface = std::array<FaceLoad, 4>;
// The shares of the four nodes in the charge of a particle at x, which must lie in the cell.
inline FaceLoad node_shares(const WalkCell &cell, const V3 &x) {
  const auto w = cell.barycentric(x);
  // The tolerance is at least 1e-9; evaluate it only when that is exceeded.
  if (!(std::min({w[0], w[1], w[2], w[3]}) >= -1e-9))
    require(*std::min_element(w.begin(), w.end()) >= -cell.barycentric_tolerance(x, 1e-9),
            "Particle outside its owning cell during deposition");
  return w;
}
// n, n v and n v^2 of the particles of a species in a cell.
inline void add_moments(double weight, const V3 &v, double *m) {
  m[0] += weight;
  for (int d = 0; d < 3; ++d) {
    m[1 + d] += weight * v[d];
    m[4 + d] += weight * v[d] * v[d];
  }
}
void verify_defects(MPI_Comm);
struct ReservoirFeedback {
  double log_scale = 0, measured_density = 0;
  std::uint64_t updates = 0;
};
struct ReservoirLayer {
  V3 point{}, outward{};
  double volume = 0, offset = 0, width = 0;
  bool contains(const Cell &c) const {
    const double distance = dot(point - c.center(), outward);
    return c.material == 1 && distance >= offset && distance < offset + width;
  }
};
// A face through which particles enter, or that emits them, with the constant factors of its sources.
struct SourceFace {
  PetscInt cell_id = 0; // Cell::id, the key of its random stream
  int cell = 0, face = 0, tag = 0;
  double area = 0;
  V3 inward{};
  std::array<double, 2> emission{}; // flux of photoelectrons and of thermal electrons
};
// The plane formed by all faces of an open tag; fails unless they are coplanar exterior plasma faces.
struct OpenPlane {
  V3 point{}, outward{};
};
OpenPlane open_plane(const Mesh &, int tag, const std::string &purpose);
struct ParticleSet {
  const Mesh &mesh;
  ParticleStore particles;
  std::vector<Flight> born; // by the sources of this step; drift moves them and leaves none
  // The velocities still lack the closing half kick of the last step.
  bool unfinished = false;
  // This rank's shares of the plasma charge and the kinetic energy after the last closing kick.
  std::array<double, 2> finished{};
  // By cell: the other cells that the particles now in it crossed in the last step.
  std::vector<int> crossings;
  // By cell: the seconds that this rank spends on its sources, its particles and their hits, about. For the load
  // balance, which sets it to zeros. Empty when nobody wants to know.
  std::vector<double> cell_seconds;
  FlightExchange outgoing; // of drift, and empty outside it
  std::vector<CellSurface> surface;
  std::vector<std::uint64_t> birth_counter;
  std::vector<unsigned char> weight_selected;
  // Local cumulative shares, restored on rank zero like the surface energy ledger.
  std::uint64_t weight_splits = 0, weight_children = 0, weight_merges = 0, weight_removed = 0;
  double weight_potential_change = 0, weight_kinetic_change = 0;
  // Last call's local elapsed time (zero on skipped steps), not checkpoint state.
  double weight_control_seconds = 0;
  Physics physics;
  V3 external_magnetic{}; // that another program adds to the one of the physics
  V3 magnetic() const { return physics.magnetic + external_magnetic; }
  // Rank-local shares; their global sum is the body's total charge. Repartition
  // does not move these scalar shares; restart assigns the total to rank zero.
  std::map<int, ChargeSum> floating_charge;
  double conducted_charge = 0; // rank-local sum of Field::conducted
  // Replicated scalar controller state; independent of cell/rank ownership.
  std::map<std::pair<int, int>, ReservoirFeedback> reservoir_feedback; // (tag,species)
  std::map<int, ReservoirLayer> reservoir_layers;
  std::unique_ptr<OuterSheath> sheath; // set by configure when a reservoir is an outer_sheath
  SurfaceObservables observables;
  // Derived from the mesh and the physics by refresh_mesh, not checkpoint state.
  std::vector<Species> inflow;           // the species as they enter the plasma
  std::vector<SourceFace> source_faces;  // in the order of the cells
  std::vector<double> source_flux;       // by face and species; negative where the species does not enter
  std::vector<std::size_t> source_cells; // the first source face of each cell that has any, and the end
  ExponentialAverages averages;
  ChargeSum electrode_charge, external_charge;
  double absorbed_energy = 0, external_energy = 0, emitted_energy = 0, reflection_heat = 0;
  double sliding_heat = 0;
  std::uint64_t dielectric_hits = 0, electrode_hits = 0, migrations = 0;
  std::uint64_t injected = 0, emitted = 0, escaped = 0, reflected = 0;
  std::uint64_t surface_hops = 0, surface_slides = 0;
  std::uint64_t exchange_rounds = 0; // migration rounds of this run, not restart state
  std::size_t peak_wall_records = 0; // transient capacity high-water mark, not restart state
  explicit ParticleSet(const Mesh &m)
      : mesh(m), surface(m.cells.size()), birth_counter(m.cells.size()) {
    refresh_mesh();
  }
  // After a change of the mesh partition; configure calls it for a change of the physics.
  void refresh_mesh();
  void initialize(int ppc, double density, double ion_mass, double ion_temperature,
                  std::uint64_t seed);
  void initialize(Physics model);
  void configure(Physics model);
  Particle create_particle(int cell, int species, const V3 &x, const V3 &v, double weight);
  // A secondary electron has such a number instead of an ID until the end of the step in which it is born.
  static constexpr std::uint64_t provisional = std::uint64_t{1} << 63;
  // Stores surface_charging_factor times the charge carried to or from the surface and returns
  // the excess. Serial callers add it to external_charge, which this must not touch: births call
  // it from worker threads.
  double surface_transfer(int cell, int face, const V3 &x, double carried);
  // Secondary electrons from a point of a face. emitted is their species as it leaves the surface, see emission.
  // They have provisional numbers; drift gives those that come to rest in it their IDs.
  void emit_electrons(int cell, int face, const V3 &x, double remaining, int species, const Species &emitted,
                      std::uint64_t number, Random &, const Field *, std::vector<Flight> &);
  Species emission(int species, double temperature) const; // at rest, with this temperature
  // Reverse traversal is useful for checking stream/commit-order independence.
  void inject_sources(const Field &, double dt, std::uint64_t step, bool reverse_faces = false);
  void configure_reservoirs();
  void update_reservoirs(double dt);
  void configure_weights();
  // Returns the cells whose particles may have changed or taken other places.
  std::vector<int> control_weights(const Field &, double dt, std::uint64_t step);
  // Velocity Verlet up to the new positions. The closing half kick of the step is due with the field that is
  // solved for next; the following advance performs it on its way, unless finish_step does so before.
  void advance(const Field &field, double dt, std::uint64_t step) { advance(field, dt, step, nullptr, nullptr); }
  // advance and deposit in one, to the same bits.
  void advance_and_deposit(Field &, double dt, std::uint64_t step, std::vector<double> *moments = nullptr);
  // The closing half kick now, if it is still due. Returns the plasma charge and the kinetic energy after it:
  // this rank's shares, or the global sums.
  std::array<double, 2> finish_step_share(const Field &);
  std::array<double, 2> finish_step(const Field &);
  void deposit(Field &field, std::vector<double> *moments = nullptr) const;
  // Leakage through and along the dielectrics during the step that field was just solved for.
  void conduct(Field &field);
  void sort_by_cell();
  void kick(const Field &field, double dt);
  // Move all particles by dt and exchange them between the ranks. With a field, the closing kick of the last
  // step and the first half kick of this one go before. The charge that has come to rest is added to the
  // plasma load of loaded and its moments to moments, where these are given.
  void drift(double dt, const Field *field = nullptr, Field *loaded = nullptr, std::vector<double> *moments = nullptr);
  double charge(const Particle &p) const { return physics.species[p.species].charge; }
  double mass(const Particle &p) const { return physics.species[p.species].mass; }
  double charge_mass(const Particle &p) const { return charge(p) / mass(p); }
  // Sums over particles run over blocks of so many, the same reduction tree for every number of threads.
  static constexpr std::size_t sum_block = 2048;
  // These three are global and include the births that wait for drift.
  double plasma_charge() const;
  double kinetic_energy() const;
  std::uint64_t count() const;
  double surface_charge() const;
  double surface_charge_share() const; // of this rank
  std::map<int, double> body_charges() const;
private:
  Particle make_particle(std::uint64_t id, int cell, int species, const V3 &x, const V3 &v, double weight) const;
  std::uint64_t next_id(int cell);
  // Gives the secondaries at these places of the store, which have come to rest, their IDs.
  void name_secondaries(const std::vector<std::size_t> &places);
  // A deposition in parts: the first clears the loads, the last assembles them. In between, add the
  // particles from first on; the order within each cell is that of the storage. deposit_again repeats it for
  // some cells.
  void begin_deposit(Field &field, std::vector<double> *moments) const;
  void add_deposit(Field &field, std::size_t first, std::vector<double> *moments) const;
  void deposit_again(Field &field, const std::vector<int> &cells, std::vector<double> *moments) const;
  void end_deposit(Field &field) const;
  void advance(const Field &, double dt, std::uint64_t step, Field *loaded, std::vector<double> *moments);
  // Queues the flight for the rank whose cell it has come to.
  void send(const Flight &, const ParticleWallState *, int rank);
};
void verify_weights(MPI_Comm, const std::string &directory);
} // namespace ps
