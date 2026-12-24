#include "talus/options.hpp"
#include "talus/models.hpp"
#include "talus/mesh.hpp"
#include <algorithm>
#include <iomanip>
#include <set>
#include <sstream>

namespace ps {
namespace {
bool present(const std::string &key) {
  PetscBool set = PETSC_FALSE;
  PS_PETSC(ps::OptionsHasName(nullptr, nullptr, key.c_str(), &set));
  return set;
}
double real(const std::string &key, double value) {
  PS_PETSC(ps::OptionsGetReal(nullptr, nullptr, key.c_str(), &value, nullptr));
  require(is_finite(value), "Nonfinite option " + key);
  return value;
}
int integer(const std::string &key, int value) {
  PetscInt result = value;
  PS_PETSC(ps::OptionsGetInt(nullptr, nullptr, key.c_str(), &result, nullptr));
  require(result >= std::numeric_limits<int>::min() && result <= std::numeric_limits<int>::max(),
          "Integer option out of range " + key);
  return static_cast<int>(result);
}
V3 vector(const std::string &key, V3 value) {
  PetscInt count = 3;
  PetscBool set = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetRealArray(nullptr, nullptr, key.c_str(), value.data(), &count, &set));
  require(!set || count == 3, key + " requires three comma-separated components");
  for (double x : value)
    require(is_finite(x), "Nonfinite option " + key);
  return value;
}
std::vector<int> tags(const std::string &key, const std::vector<int> &defaults = {}) {
  PetscInt values[1024], count = 1024;
  PetscBool set = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetIntArray(nullptr, nullptr, key.c_str(), values, &count, &set));
  if (!set)
    return defaults;
  require(key != "-floating_tags" || count > 0, "-floating_tags requires at least one tag");
  require(count < 1024, "Too many tags in " + key);
  std::vector<int> result;
  for (PetscInt i = 0; i < count; ++i) {
    require(values[i] > 0 && values[i] <= std::numeric_limits<int>::max(), "Invalid surface tag");
    result.push_back(static_cast<int>(values[i]));
  }
  std::sort(result.begin(), result.end());
  require(std::adjacent_find(result.begin(), result.end()) == result.end(), "Repeated surface tag");
  return result;
}
double normal_variance(const Species &s, const V3 &n) {
  double value = 0;
  for (int d = 0; d < 3; ++d)
    value += n[d] * n[d] * s.temperature[d] / s.mass;
  return value;
}
double positive_normal_mean(double mean, double sigma) {
  if (sigma == 0)
    return std::max(0., mean);
  const double a = mean / sigma;
  if (a >= -8)
    return sigma *
           (std::exp(-.5 * a * a) / std::sqrt(2 * pi) + .5 * a * std::erfc(-a / std::sqrt(2.)));
  // Stable asymptotic expansion of 1 - b*sqrt(pi/2)*erfcx(b/sqrt(2)), b=-a.
  const double inv = 1 / (a * a);
  double term = inv, sum = term;
  for (int k = 1; k < 200; ++k) {
    const double next = -(2 * k + 1) * inv * term;
    if (std::abs(next) >= std::abs(term))
      break;
    sum += next;
    if (std::abs(next) <= 1e-16 * sum)
      break;
    term = next;
  }
  return sigma * std::exp(-.5 * a * a) * sum / std::sqrt(2 * pi);
}
double flux_speed(double mean, double sigma, Random &rng) {
  if (sigma == 0) {
    require(mean > 0, "Cold reservoir has no incoming flux");
    return mean;
  }
  if (mean < 0) {
    // Gamma(2,b) envelope of x exp(-(x-a)^2/2), x>0. Efficient even for a<<0.
    const double a = mean / sigma, b = .5 * (std::hypot(a, std::sqrt(8.)) - a);
    const double peak = 2 / b;
    for (int attempt = 0; attempt < 100000; ++attempt) {
      const double x = -(std::log(rng.uniform()) + std::log(rng.uniform())) / b;
      if (std::log(rng.uniform()) <= -.5 * (x - peak) * (x - peak))
        return sigma * x;
    }
    throw std::runtime_error("Flux sampler rejection budget exhausted");
  }
  if (mean == 0)
    return sigma * std::sqrt(-2 * std::log(rng.uniform()));
  // For a=mean/sigma>0, dominate x exp(-(x-a)^2/2), x>0,
  // by a full Gaussian of mass a*sqrt(2*pi), plus a shifted Rayleigh
  // of mass 1 on x>=a. Accept the Gaussian part with min(x/a,1)
  // for x>0. The accepted density is exactly the flux distribution;
  // acceptance is >=~0.77 and no erfc or inverse-CDF iterations are needed.
  const double rayleigh_probability = 1 / (1 + std::sqrt(2 * pi) * (mean / sigma));
  for (int attempt = 0; attempt < 100000; ++attempt) {
    if (rng.uniform() < rayleigh_probability)
      return mean + sigma * std::sqrt(-2 * std::log(rng.uniform()));
    const double x = mean + sigma * rng.normal();
    if (x > 0 && (x >= mean || rng.uniform() < x / mean)) return x;
  }
  throw std::runtime_error("Flux sampler rejection budget exhausted");
}
} // namespace

Species Species::inflow() const {
  Species result = *this;
  result.density = inflow_density.value_or(density);
  result.temperature = inflow_temperature.value_or(temperature);
  result.drift = inflow_drift.value_or(drift);
  return result;
}
void Species::validate() const {
  require(!name.empty() &&
              name.find_first_not_of(
                  "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-") ==
                  std::string::npos,
          "Species name must contain only letters, digits, '_' or '-'");
  require(is_finite(charge) && charge != 0 && is_finite(mass) && mass > 0 &&
              is_finite(density) && density >= 0 && is_finite(macro_weight) &&
              macro_weight >= 0 && ppc >= 0 && ppc <= 1000000,
          "Invalid parameters for species " + name);
  for (int d = 0; d < 3; ++d)
    require(is_finite(temperature[d]) && temperature[d] >= 0 && is_finite(drift[d]),
            "Invalid temperature/drift for " + name);
  const auto source = inflow();
  require(is_finite(source.density) && source.density >= 0,
          "Invalid inflow_density for " + name);
  for (int d = 0; d < 3; ++d)
    require(is_finite(source.temperature[d]) && source.temperature[d] >= 0 &&
                is_finite(source.drift[d]), "Invalid inflow_temperature/inflow_drift for " + name);
  if (inflow_target_density)
    require(is_finite(*inflow_target_density) && *inflow_target_density > 0 && !inflow_tags.empty(),
            "inflow_target_density requires positive density and inflow tags for " + name);
  for (int tag : inflow_tags)
    require(tag != 1 && tag != 2 && tag != 30 && tag != 40 && tag > 0,
            "Inflow must use an exterior, nonperiodic tag");
}
void SurfaceLaw::validate(int species_count) const {
  for (double value :
       {specular, diffuse, backscatter, energy_loss, photo_flux, thermal_flux, photo_temperature,
        thermal_temperature, secondary_temperature, yield_max, yield_peak_energy, yield_threshold})
    require(is_finite(value) && value >= 0, "Negative/nonfinite surface parameter");
  require(specular + diffuse + backscatter <= 1 && energy_loss <= 1 && yield_peak_energy > 0,
          "Reflection probabilities must sum to <=1; energy_loss must be <=1; peak energy >0");
  require(emitted_species >= -1 && emitted_species < species_count,
          "Invalid emitted species index");
  require((photo_flux == 0 && thermal_flux == 0 && yield_max == 0) || emitted_species >= 0,
          "Emission requires an emitted_species");
  for (double x : light_direction)
    require(is_finite(x), "Nonfinite light direction");
  require(is_finite(std::hypot(light_direction[0], light_direction[1], light_direction[2])),
          "Light direction magnitude is not finite");
}
double SurfaceLaw::secondary_yield(double energy) const {
  if (energy <= yield_threshold || yield_max == 0)
    return 0;
  const double x = (energy - yield_threshold) / yield_peak_energy;
  return yield_max * x * std::exp(1 - x);
}
SurfaceLaw Physics::surface(int tag) const {
  const auto it = surfaces.find(tag);
  if (it != surfaces.end())
    return it->second;
  SurfaceLaw law;
  if (tag == 20)
    law.specular = 1;
  return law;
}
bool Physics::reservoir(int tag) const {
  if (tag == 50)
    return true;
  for (const auto &s : species)
    if (std::find(s.inflow_tags.begin(), s.inflow_tags.end(), tag) != s.inflow_tags.end())
      return true;
  return false;
}
void Physics::validate() const {
  weights.validate(species);
  for (const auto &entry : reservoirs) {
    bool inflow = false;
    for (const auto &s : species)
      if (std::find(s.inflow_tags.begin(), s.inflow_tags.end(), entry.first) != s.inflow_tags.end()) {
        inflow = true;
        if (entry.second.density_matched)
          require(s.inflow().density > 0 && s.inflow_target_density.value_or(s.inflow().density) > 0,
                  "Density-matched reservoir requires positive inflow and target density for " + s.name);
      }
    require(inflow, "Reservoir settings require an inflow tag");
    const auto &r = entry.second;
    require(!r.potential || is_finite(*r.potential), "Nonfinite reservoir potential");
    require(is_finite(r.layer_width) && r.layer_width > 0 && is_finite(r.layer_offset) &&
                r.layer_offset >= 0 && is_finite(r.layer_offset + r.layer_width) &&
                is_finite(r.tau) && r.tau > 0 &&
                is_finite(r.max_scale) && r.max_scale > 1 && r.max_scale <= 1e6,
            "Reservoir requires layer_width > 0, layer_offset >= 0, tau > 0, 1 < max_scale <= 1e6");
  }
  for (const auto &body : floating) {
    require(valid_floating_tag(body.first), "Floating tag collides with a reserved tag");
    require(is_finite(body.second), "Nonfinite floating initial charge");
    require(!reservoir(body.first), "Floating conductor cannot be an inflow reservoir");
  }
  require(is_finite(surface_charging_factor) && surface_charging_factor > 0,
          "-surface_charging_factor must be positive");
  require(photo_shadow_samples >= 1 && photo_shadow_samples <= 1048577,
          "-photo_shadow_samples must be in [1,1048577]");
  require(!species.empty() && species.size() <= 1024, "nspecies must be in [1,1024]");
  std::set<std::string> names;
  for (const auto &s : species) {
    s.validate();
    require(names.insert(s.name).second, "Duplicate species name");
    if (s.inflow_target_density) {
      bool controlled = false;
      for (int tag : s.inflow_tags) {
        const auto it = reservoirs.find(tag);
        controlled = controlled || (it != reservoirs.end() && it->second.density_matched);
      }
      require(controlled, "inflow_target_density requires a density_matched reservoir for " + s.name);
    }
  }
  for (const auto &entry : surfaces) {
    require(entry.first > 0 && entry.first != 40, "Invalid surface-law tag");
    entry.second.validate(static_cast<int>(species.size()));
    const auto &law = entry.second;
    if (law.photo_flux > 0 || law.thermal_flux > 0 || law.yield_max > 0) {
      require(!reservoir(entry.first), "Surface emission cannot use an open reservoir boundary");
      require(species[law.emitted_species].charge < 0,
              "Electron emission requires a negative-charge species");
      require((law.photo_flux == 0 || law.photo_temperature > 0) &&
                  (law.thermal_flux == 0 || law.thermal_temperature > 0) &&
                  (law.yield_max == 0 || law.secondary_temperature > 0),
              "Emission requires positive temperature");
    }
  }
  for (double x : magnetic)
    require(is_finite(x), "Nonfinite magnetic field");
}
Physics read_physics(int ppc, double density, double ion_mass, double ion_temperature,
                     std::uint64_t seed) {
  Physics result;
  PetscBool shadowing = PETSC_TRUE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, "-photo_shadowing", &shadowing, nullptr));
  result.photo_shadowing = shadowing;
  result.photo_shadow_samples = integer("-photo_shadow_samples", 65);
  result.surface_charging_factor = real("-surface_charging_factor", 1);
  char loading[32] = "equal";
  PS_PETSC(ps::OptionsGetString(nullptr, nullptr, "-init_weight", loading, sizeof(loading), nullptr));
  require(std::string(loading) == "equal" || std::string(loading) == "volume",
          "-init_weight must be equal or volume");
  result.equal_weight = std::string(loading) == "equal";
  result.seed = seed;
  result.magnetic = vector("-magnetic_field", {});
  for (int tag : tags("-floating_tags"))
    result.floating[tag] = real("-floating_" + std::to_string(tag) + "_charge", 0);
  const int count = integer("-nspecies", 2);
  require(count > 0 && count <= 1024, "nspecies must be in [1,1024]");
  for (int i = 0; i < count; ++i) {
    const std::string prefix = "-species_" + std::to_string(i) + "_";
    Species s;
    s.name = i == 0 ? "electron" : i == 1 ? "ion" : "species" + std::to_string(i);
    char name[256];
    PetscBool set = PETSC_FALSE;
    PS_PETSC(ps::OptionsGetString(nullptr, nullptr, (prefix + "name").c_str(), name, sizeof(name),
                                   &set));
    if (set)
      s.name = name;
    s.charge = real(prefix + "charge", i == 0 ? -1 : 1);
    s.mass = real(prefix + "mass", i == 0 ? 1 : ion_mass);
    s.density = real(prefix + "density", i < 2 ? density : 0);
    s.ppc = integer(prefix + "ppc", ppc);
    const double temperature = i == 0 ? 1 : ion_temperature;
    s.temperature = vector(prefix + "temperature", {temperature, temperature, temperature});
    s.drift = vector(prefix + "drift", {});
    s.macro_weight = real(prefix + "weight", 0);
    s.inflow_tags = tags(prefix + "inflow_tags");
    if (present(prefix + "inflow_density"))
      s.inflow_density = real(prefix + "inflow_density", s.density);
    if (present(prefix + "inflow_temperature"))
      s.inflow_temperature = vector(prefix + "inflow_temperature", s.temperature);
    if (present(prefix + "inflow_drift"))
      s.inflow_drift = vector(prefix + "inflow_drift", s.drift);
    if (present(prefix + "inflow_target_density"))
      s.inflow_target_density = real(prefix + "inflow_target_density", s.inflow().density);
    result.species.push_back(s);
  }
  auto &w = result.weights;
  char mode[64] = "none";
  PS_PETSC(ps::OptionsGetString(nullptr, nullptr, "-weight_control", mode, sizeof(mode), nullptr));
  w.mode = mode;
  w.target_ppc = real("-weight_target_ppc", w.target_ppc);
  w.split_factor = real("-weight_split_factor", w.split_factor);
  w.jitter = real("-weight_jitter", w.jitter);
  w.velocity_width = real("-weight_merge_velocity_width", w.velocity_width);
  w.merge_max_ratio = real("-weight_merge_max_ratio", w.merge_max_ratio);
  w.every = integer("-weight_every", w.every);
  w.max_ppc = integer("-weight_max_ppc", static_cast<int>(std::min(1000000., std::max(4., 4 * w.target_ppc))));
  w.surface_tags = tags("-weight_surface_tags");
  w.distance = real("-weight_surface_distance", w.distance);
  if (present("-weight_reference_density")) {
    w.reference_density.resize(count + 1);
    PetscInt length = count + 1;
    PS_PETSC(ps::OptionsGetRealArray(nullptr, nullptr, "-weight_reference_density",
                                     w.reference_density.data(), &length, nullptr));
    w.reference_density.resize(length);
  }
  std::set<int> inflow_tags;
  for (const auto &s : result.species)
    inflow_tags.insert(s.inflow_tags.begin(), s.inflow_tags.end());
  for (int tag : inflow_tags) {
    const auto p = "-reservoir_" + std::to_string(tag) + "_";
    bool configured = false;
    for (const auto *key : {"potential", "mode", "layer_width", "layer_offset", "tau", "max_scale"})
      configured = present(p + key) || configured;
    if (!configured) continue;
    Reservoir r;
    if (present(p + "potential")) r.potential = real(p + "potential", 0);
    char mode[64] = "fixed_flux";
    PS_PETSC(ps::OptionsGetString(nullptr, nullptr, (p + "mode").c_str(), mode, sizeof(mode), nullptr));
    require(std::string(mode) == "fixed_flux" || std::string(mode) == "density_matched",
            p + "mode must be fixed_flux or density_matched");
    r.density_matched = std::string(mode) == "density_matched";
    for (const auto *key : {"layer_width", "layer_offset", "tau", "max_scale"})
      require(r.density_matched || !present(p + key), p + key + " requires density_matched mode");
    if (r.density_matched) {
      r.layer_width = real(p + "layer_width", r.layer_width);
      r.layer_offset = real(p + "layer_offset", r.layer_offset);
      r.tau = real(p + "tau", r.tau);
      r.max_scale = real(p + "max_scale", r.max_scale);
    }
    result.reservoirs.emplace(tag, r);
  }
  auto surface_tags = tags("-surface_tags", {10, 11, 20, 30, 50});
  for (const auto &body : result.floating) surface_tags.push_back(body.first);
  std::sort(surface_tags.begin(), surface_tags.end());
  surface_tags.erase(std::unique(surface_tags.begin(), surface_tags.end()), surface_tags.end());
  for (int tag : surface_tags) {
    auto law = result.surface(tag);
    const std::string prefix = "-surface_" + std::to_string(tag) + "_";
    law.specular = real(prefix + "specular", law.specular);
    law.diffuse = real(prefix + "diffuse", 0);
    law.backscatter = real(prefix + "backscatter", 0);
    law.energy_loss = real(prefix + "energy_loss", 0);
    law.emitted_species = integer(prefix + "emitted_species", -1);
    law.photo_flux = real(prefix + "photo_flux", 0);
    law.thermal_flux = real(prefix + "thermal_flux", 0);
    law.photo_temperature = real(prefix + "photo_temperature", 1);
    law.thermal_temperature = real(prefix + "thermal_temperature", 1);
    law.secondary_temperature = real(prefix + "secondary_temperature", 1);
    law.yield_max = real(prefix + "yield_max", 0);
    law.yield_peak_energy = real(prefix + "yield_peak_energy", 1);
    law.yield_threshold = real(prefix + "yield_threshold", 0);
    law.light_direction = vector(prefix + "light_direction", {});
    result.surfaces[tag] = law;
  }
  result.validate();
  return result;
}
std::string Physics::options() const {
  auto laws = surfaces;
  if (laws.empty())
    for (int tag : {10, 11, 20, 30, 50})
      laws.emplace(tag, surface(tag));
  for (const auto &body : floating) laws.emplace(body.first, surface(body.first));
  std::ostringstream out;
  out << std::setprecision(17);
  const auto vector_out = [&](const V3 &v) { out << v[0] << ',' << v[1] << ',' << v[2] << '\n'; };
  out << "-seed " << seed << "\n-nspecies " << species.size() << "\n-magnetic_field ";
  vector_out(magnetic);
  for (std::size_t i = 0; i < species.size(); ++i) {
    const auto &s = species[i];
    const auto p = "-species_" + std::to_string(i) + "_";
    out << p << "name " << s.name << '\n'
        << p << "charge " << s.charge << '\n'
        << p << "mass " << s.mass << '\n'
        << p << "density " << s.density << '\n'
        << p << "ppc " << s.ppc << '\n'
        << p << "weight " << s.macro_weight << '\n'
        << p << "temperature ";
    vector_out(s.temperature);
    out << p << "drift ";
    vector_out(s.drift);
    if (!s.inflow_tags.empty()) {
      out << p << "inflow_tags ";
      for (std::size_t j = 0; j < s.inflow_tags.size(); ++j)
        out << (j ? "," : "") << s.inflow_tags[j];
      out << '\n';
    }
    if (s.inflow_density) out << p << "inflow_density " << *s.inflow_density << '\n';
    if (s.inflow_temperature) { out << p << "inflow_temperature "; vector_out(*s.inflow_temperature); }
    if (s.inflow_drift) { out << p << "inflow_drift "; vector_out(*s.inflow_drift); }
    if (s.inflow_target_density) out << p << "inflow_target_density " << *s.inflow_target_density << '\n';
  }
  if (!laws.empty()) {
    out << "-surface_tags ";
    bool first = true;
    for (const auto &e : laws) {
      out << (first ? "" : ",") << e.first;
      first = false;
    }
    out << '\n';
  }
  for (const auto &e : laws) {
    const auto &s = e.second;
    const auto p = "-surface_" + std::to_string(e.first) + "_";
    out << p << "specular " << s.specular << '\n'
        << p << "diffuse " << s.diffuse << '\n'
        << p << "backscatter " << s.backscatter << '\n'
        << p << "energy_loss " << s.energy_loss << '\n'
        << p << "emitted_species " << s.emitted_species << '\n'
        << p << "photo_flux " << s.photo_flux << '\n'
        << p << "thermal_flux " << s.thermal_flux << '\n'
        << p << "photo_temperature " << s.photo_temperature << '\n'
        << p << "thermal_temperature " << s.thermal_temperature << '\n'
        << p << "secondary_temperature " << s.secondary_temperature << '\n'
        << p << "yield_max " << s.yield_max << '\n'
        << p << "yield_peak_energy " << s.yield_peak_energy << '\n'
        << p << "yield_threshold " << s.yield_threshold << '\n'
        << p << "light_direction ";
    vector_out(s.light_direction);
  }
  out << "-init_weight " << (equal_weight ? "equal" : "volume") << '\n';
  out << "-photo_shadowing " << (photo_shadowing ? "true" : "false") << '\n'
      << "-photo_shadow_samples " << photo_shadow_samples << '\n';
  // Written only when set, so that older checkpoints still round-trip.
  if (surface_charging_factor != 1)
    out << "-surface_charging_factor " << surface_charging_factor << '\n';
  if (!floating.empty()) {
    out << "-floating_tags ";
    bool first = true;
    for (const auto &body : floating) {
      out << (first ? "" : ",") << body.first;
      first = false;
    }
    out << '\n';
    for (const auto &body : floating)
      out << "-floating_" << body.first << "_charge " << body.second << '\n';
  }
  for (const auto &entry : reservoirs) {
    const auto &r = entry.second;
    const auto p = "-reservoir_" + std::to_string(entry.first) + "_";
    if (r.potential) out << p << "potential " << *r.potential << '\n';
    out << p << "mode " << (r.density_matched ? "density_matched" : "fixed_flux") << '\n';
    if (r.density_matched)
      out << p << "layer_width " << r.layer_width << '\n'
          << p << "layer_offset " << r.layer_offset << '\n'
          << p << "tau " << r.tau << '\n'
          << p << "max_scale " << r.max_scale << '\n';
  }
  if (weights.mode != "none") {
    out << "-weight_control " << weights.mode << '\n'
        << "-weight_target_ppc " << weights.target_ppc << '\n'
        << "-weight_split_factor " << weights.split_factor << '\n'
        << "-weight_jitter " << weights.jitter << '\n'
        << "-weight_merge_velocity_width " << weights.velocity_width << '\n'
        << "-weight_merge_max_ratio " << weights.merge_max_ratio << '\n'
        << "-weight_every " << weights.every << '\n'
        << "-weight_max_ppc " << weights.max_ppc << '\n';
    if (!weights.reference_density.empty()) {
      out << "-weight_reference_density ";
      for (std::size_t i = 0; i < weights.reference_density.size(); ++i)
        out << (i ? "," : "") << weights.reference_density[i];
      out << '\n';
    }
    if (!weights.surface_tags.empty()) {
      out << "-weight_surface_tags ";
      for (std::size_t i = 0; i < weights.surface_tags.size(); ++i)
        out << (i ? "," : "") << weights.surface_tags[i];
      out << "\n-weight_surface_distance " << weights.distance << '\n';
    }
  }
  return out.str();
}
V3 maxwell_velocity(const Species &s, Random &rng) {
  auto v = s.drift;
  for (int d = 0; d < 3; ++d)
    v[d] += std::sqrt(s.temperature[d] / s.mass) * rng.normal();
  return v;
}
double heating_rate(const Species &s, double temperature, double noise, double mean_inverse_h2, double dt) {
  const double speed = std::sqrt(std::max(temperature, 0.) / s.mass + dot(s.drift, s.drift));
  if (temperature <= 0 || speed <= 0) return 0;
  const double x = speed * dt * std::sqrt(mean_inverse_h2);
  return .03 * s.charge * s.charge / s.mass * noise * x * x / (std::pow(speed, 3) * (1 + x / 4)) / temperature;
}
std::array<double, 2> emitted_population(const Physics &model, std::size_t species) {
  std::array<double, 2> strongest{};
  for (const auto &entry : model.surfaces) {
    const auto &law = entry.second;
    if (law.emitted_species != static_cast<int>(species)) continue;
    double density = 0, pressure = 0;
    const auto add = [&](double flux, double temperature) {
      if (flux <= 0 || temperature <= 0) return;
      const double n = 2 * flux / std::sqrt(2 * temperature / (std::acos(-1.) * model.species[species].mass));
      density += n;
      pressure += n * temperature;
    };
    add(law.photo_flux, law.photo_temperature);
    add(law.thermal_flux, law.thermal_temperature);
    if (density > strongest[0]) strongest = {density, pressure / density};
  }
  return strongest;
}
double incoming_flux(const Species &s, const V3 &n) {
  require(std::abs(dot(n, n) - 1) < 1e-10, "Flux requires a unit normal");
  return s.density * positive_normal_mean(dot(s.drift, n), std::sqrt(normal_variance(s, n)));
}
V3 incoming_velocity(const Species &s, const V3 &n, Random &rng) {
  const double variance = normal_variance(s, n), mean = dot(s.drift, n);
  const double vn = flux_speed(mean, std::sqrt(variance), rng);
  auto v = maxwell_velocity(s, rng);
  if (variance > 0) {
    const double delta = (vn - dot(v, n)) / variance;
    for (int d = 0; d < 3; ++d)
      v[d] += delta * s.temperature[d] * n[d] / s.mass;
  }
  require(dot(v, n) > 0, "Flux sampler produced an outgoing velocity");
  return v;
}
V3 cosine_direction(const V3 &n, Random &rng) {
  const auto a = std::abs(n[0]) < .8 ? V3{1, 0, 0} : V3{0, 1, 0};
  const auto t = (1 / norm(cross(n, a))) * cross(n, a), b = cross(n, t);
  const double mu = std::sqrt(rng.uniform()), angle = 2 * pi * rng.uniform(),
               st = std::sqrt(1 - mu * mu);
  return mu * n + (st * std::cos(angle)) * t + (st * std::sin(angle)) * b;
}
std::uint64_t stochastic_count(double expected, Random &rng) {
  require(is_finite(expected) && expected >= 0 && expected < 1e8,
          "Invalid/excessive source count per face/event; increase macro weight or reduce dt");
  const auto count = static_cast<std::uint64_t>(expected);
  return count + (rng.uniform() < expected - count ? 1 : 0);
}
} // namespace ps
