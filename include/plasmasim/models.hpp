#pragma once
#include "random.hpp"
#include "types.hpp"
#include <map>
#include <optional>

namespace ps {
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
  bool density_matched = false;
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
struct Physics {
  bool equal_weight = true;
  bool photo_shadowing = true;
  int photo_shadow_samples = 65; // centroid plus 64 fixed equal-area strata
  std::vector<Species> species;
  std::map<int, SurfaceLaw> surfaces;
  std::map<int, double> floating; // tag -> initial total charge, normalized units
  std::map<int, Reservoir> reservoirs;
  V3 magnetic{}; // Uniform, fixed B, in me/(e*t0).
  std::uint64_t seed = 42;
  SurfaceLaw surface(int tag) const;
  bool reservoir(int tag) const;
  void validate() const;
  std::string options() const;
};
Physics read_physics(int ppc, double density, double ion_mass, double ion_temperature,
                     std::uint64_t seed);
V3 boris_velocity(const V3 &velocity, const V3 &electric, const V3 &magnetic, double charge_mass,
                  double dt);
V3 maxwell_velocity(const Species &, Random &);
// inward must be a unit normal; diagonal Cartesian covariance T_i/m.
double incoming_flux(const Species &, const V3 &inward);
V3 incoming_velocity(const Species &, const V3 &inward, Random &);
V3 cosine_direction(const V3 &inward, Random &);
std::uint64_t stochastic_count(double expected, Random &);
} // namespace ps
