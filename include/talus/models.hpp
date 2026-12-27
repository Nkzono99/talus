#pragma once
#include "random.hpp"
#include "types.hpp"
#include <map>
#include <optional>

namespace ps {
constexpr int most_species = 64;
struct Species {
  std::string name;
  double charge = -1, mass = 1, density = 1, macro_weight = 0;
  V3 temperature{1, 1, 1}, drift{};
  int ppc = 8;
  std::vector<int> inflow_tags;
  std::optional<double> inflow_density, inflow_target_density;
  std::optional<V3> inflow_temperature, inflow_drift;
  Species inflow() const;
  void validate() const;
};
struct Reservoir {
  std::optional<double> potential;
  bool density_matched = false, outer_sheath = false;
  double layer_width = 1, layer_offset = 0, tau = 100, max_scale = 100;
};
struct SurfaceLaw {
  double specular = 0, diffuse = 0, backscatter = 0, energy_loss = 0;
  int emitted_species = -1;
  double photo_flux = 0, thermal_flux = 0;
  double photo_temperature = 1, thermal_temperature = 1, secondary_temperature = 1;
  double yield_max = 0, yield_peak_energy = 1, yield_threshold = 0;
  V3 light_direction{}; // Direction of incident photons; zero means prescribed uniform flux.
  void validate(int species_count) const;
  double secondary_yield(double incident_energy) const;
};
struct WeightControl {
  std::string mode = "none";
  double target_ppc = 8, split_factor = 2, jitter = .1, distance = 0, velocity_width = 1;
  double merge_max_ratio = 1; // Maximum merged weight / birth weight; 0 disables this cap.
  int every = 1, max_ppc = 32;
  std::vector<double> reference_density; // Empty: species density. One value or one per species.
  std::vector<int> surface_tags; // Empty: all plasma cells; otherwise center-to-triangle distance.
  bool due(std::uint64_t step) const { return mode != "none" && step % every == 0; }
  void validate(const std::vector<Species> &) const;
};
// Coupling of the outer_sheath reservoir to a one-dimensional sheath above it (outer_sheath.hpp).
// Normalized units; an empty value stands for the default written next to it.
struct SheathOptions {
  std::string outer_model = "zhao", closure = "combined", initial_branch = "auto", initial_order;
  double reference_density_m3 = 0, reference_temperature_ev = 0; // the units behind the normalization
  int electron_species = 0, ion_species = 1;
  int update_interval = 2000, update_start = 0; // steps
  bool init_from_profile = true, barrier_reflection = true, reservoir_injection = true;
  double height = 0; // of the plane above the surface; 0: plasma volume / plane area
  double initial_emission_density = 0, initial_emission_temperature = 0; // 0: from the surface laws
  double column_height = 0;
  double ion_pressure_factor = 1, upstream_band_tolerance = 0;
  double source_relaxation = .5, field_relaxation = .3, potential_relaxation = .5;
  double current_sigma = .02, combined_max_chi2 = 10, hold_chi_j = 3;
  int hold_max_windows = 10;
  std::optional<double> upstream_field_floor; // .002 V/m
  std::optional<double> field_sigma;          // .005 V/m
  std::optional<double> scan_span, scan_step, max_step; // .6, .01, .1 V
  void validate() const;
};
inline constexpr const char *sheath_models[] = {"zhao", "crossflow", "rarefaction", "finite_column", "presheath"};
struct Physics {
  WeightControl weights;
  bool equal_weight = true;
  // Surface charge stored per unit of charge that arrives or leaves; > 1 shortens slow charging.
  double surface_charging_factor = 1;
  bool photo_shadowing = true;
  int photo_shadow_samples = 65; // centroid plus 64 fixed equal-area strata
  std::vector<Species> species;
  std::map<int, SurfaceLaw> surfaces;
  std::map<int, double> floating; // tag -> initial total charge, normalized units
  std::map<int, Reservoir> reservoirs;
  SheathOptions sheath;
  V3 magnetic{}; // Uniform, fixed B, in me/(e*t0).
  std::uint64_t seed = 42;
  SurfaceLaw surface(int tag) const;
  bool reservoir(int tag) const;
  int sheath_tag() const; // the outer_sheath reservoir, or 0
  void validate() const;
  std::string options() const;
};
Physics read_physics(int ppc, double density, double ion_mass, double ion_temperature,
                     std::uint64_t seed);
inline V3 boris_velocity(const V3 &v, const V3 &e, const V3 &b, double qm, double dt) {
  if (dot(b, b) == 0)
    return v + (qm * dt) * e;
  const auto minus = v + (.5 * qm * dt) * e;
  const auto t = (.5 * qm * dt) * b, s = (2 / (1 + dot(t, t))) * t;
  return minus + cross(minus + cross(minus, t), s) + (.5 * qm * dt) * e;
}
V3 maxwell_velocity(const Species &, Random &);
// inward must be a unit normal; diagonal Cartesian covariance T_i/m.
double incoming_flux(const Species &, const V3 &inward);
// Relative growth of the temperature per unit time by numerical heating, for a species that stays in cells with
// the given mean of 1/h^2, h = (6 V)^(1/3). noise is the sum of n q^2 w over all species. The coefficient was
// measured in periodic plasmas for v dt/h = 0.1-3.2 and h = 0.06-1 Debye lengths (docs/validation.md).
double heating_rate(const Species &, double temperature, double noise, double mean_inverse_h2, double dt);
// Density and temperature of the electrons that the strongest surface emits, next to that surface: a flux F that
// leaves and returns as a half Maxwellian has the density 2 F / sqrt(2 T / (pi m)).
std::array<double, 2> emitted_population(const Physics &, std::size_t species);
V3 incoming_velocity(const Species &, const V3 &inward, Random &);
// The same distribution given its speed along inward.
V3 velocity_at_normal_speed(const Species &, const V3 &inward, double speed, Random &);
double normal_temperature(const Species &, const V3 &direction);
double flux_speed(double mean, double sigma, Random &);
V3 cosine_direction(const V3 &inward, Random &);
std::uint64_t stochastic_count(double expected, Random &);
} // namespace ps
