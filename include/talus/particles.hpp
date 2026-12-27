#pragma once
#include "field.hpp"
#include "models.hpp"
#include "surface.hpp"
#include "averages.hpp"
#include "distributed.hpp"
#include "outer_sheath.hpp"

namespace ps {
struct Particle {
  std::uint64_t id = 0;
  RandomState random_state{};
  V3 x{}, v{};
  double weight = 1, remaining = 0;
  double end_kick = 0;
  // Charge and mass follow from the species: ParticleSet::charge() and mass().
  int cell = 0, species = 0, crossings = 0;
  // Index into drift's sparse transient wall records; occupies former padding.
  int wall_state = -1;
};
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
  std::vector<Particle> particles;
  // Reused by stable parallel drift compaction; transient, never checkpointed.
  std::vector<Particle> drift_buffer;
  // Migrants queued in drift, each followed by its wall state if it has one; empty outside it.
  NeighborExchange<Flight> outgoing;
  std::vector<CellSurface> surface;
  std::vector<std::uint64_t> birth_counter;
  std::vector<unsigned char> weight_selected;
  // Local cumulative shares, restored on rank zero like the surface energy ledger.
  std::uint64_t weight_splits = 0, weight_children = 0, weight_merges = 0, weight_removed = 0;
  double weight_potential_change = 0, weight_kinetic_change = 0;
  // Last call's local elapsed time (zero on skipped steps), not checkpoint state.
  double weight_control_seconds = 0;
  Physics physics;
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
  std::vector<int> tagged_cells;         // cells with a tagged face; the others carry no surface charge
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
  // Stores surface_charging_factor times the charge carried to or from the surface and returns
  // the excess. Serial callers add it to external_charge, which this must not touch: births call
  // it from worker threads.
  double surface_transfer(int cell, int face, const V3 &x, double carried);
  void emit_electrons(int cell, int face, const V3 &x, double remaining, double temperature,
                      std::uint64_t number, Random &, const Field *, std::vector<Flight> &,
                      SurfaceEvent kind = secondary_event);
  // Reverse traversal is useful for checking stream/commit-order independence.
  void inject_sources(const Field &, double dt, std::uint64_t step, bool reverse_faces = false);
  void configure_reservoirs();
  void update_reservoirs(double dt);
  void configure_weights();
  void control_weights(const Field &, double dt, std::uint64_t step);
  void advance(const Field &, double dt, std::uint64_t step);
  // advance and deposit in one, to the same bits: what has come to rest is deposited while
  // the messages between the ranks are under way.
  void advance_and_deposit(Field &, double dt, std::uint64_t step, std::vector<double> *moments = nullptr);
  // Returns {plasma charge, final kinetic energy}, computed with the kick: this rank's shares, or the global sums.
  std::array<double, 2> finish_step_share(const Field &);
  std::array<double, 2> finish_step(const Field &);
  void deposit(Field &field, std::vector<double> *moments = nullptr) const;
  // Leakage through and along the dielectrics during the step that field was just solved for.
  void conduct(Field &field);
  void sort_by_cell();
  // Velocity Verlet: kick half step, trace drift and migrate, solve, kick half.
  void kick(const Field &field, double dt);
  // While messages are under way, drift calls at_rest: all particles then in the set have ended their
  // step, and later ones are appended.
  void drift(double dt, bool prepared = false, const Field *field = nullptr, std::size_t kick_count = 0,
             const std::function<void()> &at_rest = {});
  double charge(const Particle &p) const { return physics.species[p.species].charge; }
  double mass(const Particle &p) const { return physics.species[p.species].mass; }
  double charge_mass(const Particle &p) const { return charge(p) / mass(p); }
  double plasma_charge() const;
  double surface_charge() const;
  double surface_charge_share() const; // of this rank
  std::map<int, double> body_charges() const;
  double kinetic_energy() const;
  std::uint64_t count() const;
private:
  // A deposition in parts: the first clears the loads, the last assembles them. In between, add the
  // particles from first on; the order within each cell is that of the storage.
  void begin_deposit(Field &field, std::vector<double> *moments) const;
  void add_deposit(Field &field, std::size_t first, std::vector<double> *moments) const;
  void end_deposit(Field &field) const;
  void advance(const Field &, double dt, std::uint64_t step, const std::function<void()> &at_rest);
};
void verify_weights(MPI_Comm, const std::string &directory);
} // namespace ps
