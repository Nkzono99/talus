#pragma once
#include "case.hpp"
#include "models.hpp"
#include "weight_sum.hpp"
#include <ostream>

namespace ps {
class Field;
struct ParticleSet;
// Upstream plasma and outer model, and the conditions on the plane. Both are shared with
// src/sheath_bridge.f90: SI units, energies in eV, potentials relative to the undisturbed
// plasma upstream, normal velocities positive toward the plane.
struct SheathConfig {
  int model = 0, reserved = 0; // index in sheath_models
  double ion_density = 0, ion_speed = 0, ion_temperature = 0, ion_pressure_factor = 1, ion_mass = 0;
  double electron_density = 0, electron_temperature = 0, electron_drift = 0, electron_mass = 0;
  double column_height = 0, upstream_field_floor = 0, upstream_band_tolerance = 0;
};
inline constexpr int sheath_table = 1024; // bins an energy table of the outer model can hold
struct SheathState {
  int branch = 0, edge_bins = 0, replaced_bins = 0, reserved = 0; // branch: 1 + index in sheath_branches
  double potential = 0, field = 0, path_minimum = 0, edge_potential = 0;
  // Access: lowest upstream energy that reaches the plane. Barrier: normal energy on the
  // plane below which an outgoing particle comes back.
  double electron_access = 0, electron_barrier = 0, ion_access = 0, ion_barrier = 0;
  double electron_density = 0, electron_temperature = 0, electron_drift = 0;
  double ion_entry_speed = 0, ion_entry_potential = 0;
  double electron_flux = 0, replaced_flux = 0, ion_flux = 0; // toward the plane
  double emitted_flux = 0, emitted_escape_flux = 0, emitted_return_flux = 0, current = 0;
  std::array<double, sheath_table + 1> edge_energy{};
  std::array<double, sheath_table> edge_flux{};
  std::array<double, sheath_table + 1> replaced_energy{};
  std::array<double, sheath_table> replaced_bin_flux{};
};
inline constexpr const char *sheath_branches[] = {"A", "B", "C", "B_out", "B_nw"};

// Couples one open plane of the box to a stationary one-dimensional sheath above it. The box
// supplies the spectrum of the electrons that leave through the plane and the electric field just
// below it; sheath-model returns the potential of the plane, the barrier that sends slow particles
// back, and the plasma that enters. The applied state is constant within a window of steps.
class OuterSheath {
public:
  enum class Action { initial, delayed, combined, held, gated, zero_current, kept };
  // What the last window observed and what the plane was set to (SI, eV).
  struct Report {
    int step = 0;
    Action action = Action::initial;
    double seconds = 0, change = 0, observed_flux = 0, observed_energy = 0;
    double sigma_field = 0, sigma_current = 0, chi_field = 0, chi_current = 0;
    double target = 0, chi2 = 0;
    int expansions = 0;
    std::string message;
  };
  // Everything a restart needs; the window sums are global.
  struct Saved {
    std::vector<std::int64_t> counts;
    std::vector<double> values;
    std::vector<std::uint64_t> sums;
  };

  OuterSheath(const ParticleSet &, int tag);
  static bool available();
  // Apply the zero-current solution above the emitting surface. Collective.
  void start();
  int tag() const { return tag_; }
  double potential() const { return state_.potential / units_.factor("potential"); }
  const SheathState &state() const { return state_; }
  const SheathConfig &config() const { return config_; }
  double height() const { return height_; }
  double inner_field() const { return field_mean_; }
  // Record a particle that reaches the plane from below; true when the outer region returns it.
  // The normal energy is normalized. Called serially on each rank.
  bool returns(int species, double normal_energy, double weight);
  bool supplies(int species) const {
    return options_.reservoir_injection && (species == options_.electron_species || species == options_.ion_species);
  }
  double inflow_flux(int species) const; // normalized number flux through the plane
  V3 inflow_velocity(int species, const V3 &inward, Random &) const;
  // Call after every field solve. At the end of a window, moves the plane potential for the
  // following steps and returns true. Collective.
  bool end_step(Field &, int step, double dt);
  static void csv_header(std::ostream &);
  void csv(std::ostream &, double time) const; // normalized units
  static void spectrum_header(std::ostream &);
  void spectrum(std::ostream &) const;
  const Report &report() const { return report_; }
  Saved save() const; // collective
  void restore(const Saved &);

  // Outer solutions, separated from the coupling for the verification.
  struct Source {
    std::vector<double> flux;             // per bin of edges(); empty: half-Maxwellian below
    double density = 0, temperature = 0;
  };
  const std::vector<double> &edges() const { return edges_; }
  std::vector<SheathState> roots(const Source &, const std::string &order, std::string &message) const;
  std::vector<SheathState> states_at(const Source &, double potential, const SheathState *frozen,
                                     std::string &message) const;

private:
  struct Row {
    bool valid = false;
    int branch = 0;
    double potential = 0, minimum = 0, field = 0, current = 0;
  };
  struct Scan;
  MPI_Comm comm_;
  int rank_ = 0, size_ = 1, tag_ = 0;
  SheathOptions options_;
  CaseUnits units_;
  Species electron_, ion_;
  std::vector<double> charge_; // of every species
  SheathConfig config_;
  double area_ = 0, height_ = 0;               // normalized
  double emission_flux_ = 0, emission_energy_ = 0; // surface emission per unit plane area; mean T
  double sigma_ = 0, span_ = 0, step_ = 0, max_step_ = 0; // SI
  std::vector<double> edges_;

  SheathState state_;
  bool started_ = false, field_set_ = false, have_source_ = false;
  int window_ = 0, held_ = 0;
  std::int64_t updates_ = 0;
  double field_sum_ = 0, field_mean_ = 0, field_variance_ = 0;
  std::vector<double> source_;                 // applied spectrum, SI flux per bin
  std::vector<double> observed_;               // spectrum of the last window
  std::vector<WeightSum> spectrum_;            // this window, rank-local
  std::uint64_t outgoing_ = 0;                 // macroparticles in spectrum_
  std::vector<std::uint64_t> escaped_, reflected_; // by species, this window
  Report report_;
  std::vector<std::uint64_t> last_escaped_, last_reflected_;

  std::string next_order() const;
  double reference_flux() const;
  void filter_field(double window_mean);
  void share(std::vector<SheathState> &) const;
  std::vector<Row> scan(const Source &, const SheathState *frozen, const std::vector<int> &ks,
                        double reference) const;
  enum class Choice { applied, none, keep };
  Choice combine(const Source &, const SheathState *frozen, double reference, Report &);
  bool update(const Source &, double reference, Report &);
  void check(const SheathState &) const;
};
// Speeds of a flux-weighted drifting Maxwellian that are at least lower: x exp(-(x-mean)^2/(2 sigma^2)).
double truncated_flux_speed(double mean, double sigma, double lower, Random &);
void verify_sheath(MPI_Comm, const std::string &directory);
} // namespace ps
