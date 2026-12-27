#include "talus/outer_sheath.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <sstream>

#ifdef TALUS_SHEATH_MODEL_VERSION
extern "C" {
int talus_sheath_table_capacity();
int talus_sheath_edges(int capacity, double *edges);
int talus_sheath_roots(const ps::SheathConfig *, int bins, const double *flux, double density, double temperature,
                       const char *order, int capacity, ps::SheathState *, int *count, int length, char *message);
int talus_sheath_from_wall(const ps::SheathConfig *, double density, double temperature, double height,
                           const char *order, ps::SheathState *, int length, char *message);
int talus_sheath_states_at(const ps::SheathConfig *, int bins, const double *flux, double density,
                           double temperature, double potential, const ps::SheathState *frozen, int capacity,
                           ps::SheathState *, int *count, int length, char *message);
}
#endif

namespace ps {
namespace {
constexpr double elementary_charge = 1.602176634e-19;
constexpr int max_states = 8, message_length = 1024, max_expansions = 6;
constexpr int branch_b = 2;
enum Model { zhao, crossflow, rarefaction, finite_column, presheath };
constexpr const char *action_names[] = {"initial", "delayed", "combined", "held", "gated", "zero_current", "kept"};
// Saved counters, before the per-species ones.
enum Count { schema_count, branch_count, edge_count, replaced_count, field_set_count, source_count, window_count,
             held_count, updates_count, outgoing_count, fixed_counts };
// The scalar part of a state, potential to current.
constexpr int state_scalars = 20;
double *scalars(SheathState &s) { return &s.potential; }
static_assert(sizeof(SheathState) == 4 * sizeof(int) + sizeof(double) * (state_scalars + 4 * sheath_table + 2),
              "SheathState must match bridge_state in sheath_bridge.f90");
std::string branch_name(int code) {
  return code >= 1 && code <= 5 ? sheath_branches[code - 1] : "none";
}
int spectrum_bin(const std::vector<double> &edges, double energy) {
  // The first and last bins also take what lies below and above the grid.
  const auto next = std::upper_bound(edges.begin() + 1, edges.end() - 1, energy);
  return static_cast<int>(next - edges.begin()) - 1;
}
// Energy above lower from a table of number flux per bin, uniform inside a bin.
double table_energy(const double *edges, const double *flux, int bins, double lower, Random &rng) {
  const auto part = [&](int i) {
    if (edges[i] >= lower) return flux[i];
    return edges[i + 1] > lower ? flux[i] * (edges[i + 1] - lower) / (edges[i + 1] - edges[i]) : 0.;
  };
  double total = 0;
  for (int i = 0; i < bins; ++i) total += part(i);
  require(total > 0, "Outer sheath table has no inflow above the access energy");
  double target = rng.uniform() * total;
  int bin = bins - 1;
  while (bin > 0 && target > part(bin)) target -= part(bin--);
  const double from = std::max(lower, edges[bin]);
  return from + rng.uniform() * std::max(0., edges[bin + 1] - from);
}
} // namespace

double truncated_flux_speed(double mean, double sigma, double lower, Random &rng) {
  if (lower <= 0) return flux_speed(mean, sigma, rng);
  require(sigma > 0, "A cold distribution cannot be cut at an access energy");
  const double a = mean / sigma, b = lower / sigma;
  constexpr int budget = 100000;
  if (a > 0 && b < a + 1) {
    for (int attempt = 0; attempt < budget; ++attempt) {
      const double v = flux_speed(mean, sigma, rng);
      if (v >= lower) return v;
    }
  } else {
    // In w = x^2/2 the density is exp(-w + a sqrt(2w)). Its tangent at the cut bounds it for
    // a > 0; for a <= 0 the slope never exceeds -1.
    const double rate = a > 0 ? 1 - a / b : 1, first = .5 * b * b;
    for (int attempt = 0; attempt < budget; ++attempt) {
      const double w = first - std::log(rng.uniform()) / rate, x = std::sqrt(2 * w);
      const double excess = a > 0 ? a * (x - b) - a / b * (w - first) : a * (x - b);
      if (std::log(rng.uniform()) <= excess) return sigma * x;
    }
  }
  throw std::runtime_error("Truncated flux sampler rejection budget exhausted");
}

bool OuterSheath::available() {
#ifdef TALUS_SHEATH_MODEL_VERSION
  return true;
#else
  return false;
#endif
}
OuterSheath::OuterSheath(const ParticleSet &particles, int tag)
    : comm_(particles.mesh.comm), tag_(tag), options_(particles.physics.sheath),
      units_(options_.reference_density_m3, options_.reference_temperature_ev) {
  require(available(), "This build has no outer sheath model; configure it with "
                       "-DTALUS_SHEATH_MODEL=<source tree of sheath-model v0.15>");
  MPI_Comm_rank(comm_, &rank_);
  MPI_Comm_size(comm_, &size_);
  const auto &mesh = particles.mesh;
  const auto &physics = particles.physics;
  electron_ = physics.species.at(options_.electron_species).inflow();
  ion_ = physics.species.at(options_.ion_species).inflow();
  for (const auto &s : physics.species) charge_.push_back(s.charge);
  escaped_.assign(charge_.size(), 0);
  reflected_ = last_escaped_ = last_reflected_ = escaped_;
  const auto plane = open_plane(mesh, tag, "The outer sheath");
  const auto inward = -1. * plane.outward;

  // Exact sums: the plane state must not depend on the partition.
  WeightSum area, volume, emission, heat;
  for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
    const auto &c = mesh.cells[ci];
    if (c.material != 1) continue;
    volume.add(c.volume);
    for (int face = 0; face < 4; ++face) {
      const int boundary = c.boundary[face];
      if (boundary == tag) area.add(c.area(face));
      const auto entry = physics.surfaces.find(boundary);
      if (entry == physics.surfaces.end() || boundary == tag) continue;
      const auto &law = entry->second;
      if (law.photo_flux == 0 && law.thermal_flux == 0) continue;
      const double magnitude = norm(law.light_direction);
      const double light = magnitude == 0 ? 1 : std::max(0., dot(c.outward(face), (1 / magnitude) * law.light_direction));
      const auto &observables = particles.observables;
      const double lit = observables.faces[observables.index(c, face)].lit_fraction;
      const double photo = law.photo_flux * light * lit * c.area(face), thermal = law.thermal_flux * c.area(face);
      emission.add(photo + thermal);
      heat.add(photo * law.photo_temperature + thermal * law.thermal_temperature);
    }
  }
  area_ = area.global(comm_);
  height_ = options_.height > 0 ? options_.height : volume.global(comm_) / area_;
  const double emitted = emission.global(comm_), energy = heat.global(comm_);
  emission_flux_ = emitted / area_;
  emission_energy_ = emitted > 0 ? energy / emitted : 1;

  const double velocity = units_.factor("velocity");
  while (options_.outer_model != sheath_models[config_.model]) ++config_.model;
  config_.ion_density = ion_.density * units_.density_m3;
  config_.ion_speed = dot(ion_.drift, inward) * velocity;
  config_.ion_temperature = normal_temperature(ion_, inward) * units_.temperature_ev;
  config_.ion_pressure_factor = options_.ion_pressure_factor;
  config_.ion_mass = ion_.mass * units_.factor("mass");
  config_.electron_density = electron_.density * units_.density_m3;
  config_.electron_temperature = normal_temperature(electron_, inward) * units_.temperature_ev;
  config_.electron_drift = dot(electron_.drift, inward) * velocity;
  config_.electron_mass = electron_.mass * units_.factor("mass");
  config_.column_height = options_.column_height * units_.factor("length");
  config_.upstream_band_tolerance = options_.upstream_band_tolerance;
  const auto physical = [&](const std::optional<double> &value, const char *unit, double missing) {
    return value ? *value * units_.factor(unit) : missing;
  };
  config_.upstream_field_floor = physical(options_.upstream_field_floor, "electric_field", .002);
  sigma_ = physical(options_.field_sigma, "electric_field", .005);
  span_ = physical(options_.scan_span, "potential", .6);
  step_ = physical(options_.scan_step, "potential", .01);
  max_step_ = physical(options_.max_step, "potential", .1);
  require(span_ / step_ < 1e5, "Outer sheath scan_span / scan_step is too large");
  require(config_.electron_temperature > 0, "The outer sheath needs a positive electron temperature");
  require(config_.model == rarefaction || config_.ion_speed > 0,
          "The outer sheath needs ions that drift into the box through its plane");
  // The models that need a neutral or current-free plasma upstream check it more tightly than
  // rounded inputs agree: accept 0.1 % and use the ion values.
  const auto close = [](double a, double b) { return std::abs(a - b) <= 1e-3 * std::abs(b); };
  if (config_.model == crossflow || config_.model == rarefaction || config_.model == presheath) {
    require(close(config_.electron_density, config_.ion_density),
            options_.outer_model + " needs equal electron and ion densities upstream");
    config_.electron_density = config_.ion_density;
  }
  if (config_.model == rarefaction) config_.electron_drift = 0;
  if (config_.model == crossflow) {
    require(close(config_.electron_drift, config_.ion_speed),
            "crossflow needs equal electron and ion drifts along the normal of the plane");
    config_.electron_drift = config_.ion_speed;
  }
#ifdef TALUS_SHEATH_MODEL_VERSION
  require(talus_sheath_table_capacity() == sheath_table, "Outer sheath table layout mismatch");
  edges_.resize(sheath_table + 1);
  const int bins = talus_sheath_edges(sheath_table + 1, edges_.data());
  require(bins > 0, "Outer sheath energy grid exceeds the table size");
  edges_.resize(bins + 1);
#endif
  spectrum_.resize(edges_.size() - 1);
  source_.assign(spectrum_.size(), 0);
  observed_ = source_;
}

// --- Outer solutions -------------------------------------------------------------------------
std::vector<SheathState> OuterSheath::roots(const Source &source, const std::string &order, std::string &message) const {
  std::vector<SheathState> states(max_states);
  int count = 0;
#ifdef TALUS_SHEATH_MODEL_VERSION
  char text[message_length] = "";
  const int status = talus_sheath_roots(&config_, static_cast<int>(source.flux.size()), source.flux.data(),
                                        source.density, source.temperature, order.c_str(), max_states,
                                        states.data(), &count, message_length, text);
  message = text;
  if (status) count = 0;
#else
  (void)source, (void)order, (void)message;
#endif
  states.resize(count);
  return states;
}
std::vector<SheathState> OuterSheath::states_at(const Source &source, double potential, const SheathState *frozen,
                                                std::string &message) const {
  std::vector<SheathState> states(max_states);
  int count = 0;
#ifdef TALUS_SHEATH_MODEL_VERSION
  char text[message_length] = "";
  const int status = talus_sheath_states_at(&config_, static_cast<int>(source.flux.size()), source.flux.data(),
                                            source.density, source.temperature, potential, frozen, max_states,
                                            states.data(), &count, message_length, text);
  message = text;
  if (status) count = 0;
#else
  (void)source, (void)potential, (void)frozen, (void)message;
#endif
  states.resize(count);
  return states;
}
// Rank zero solves; every rank continues with its bits.
void OuterSheath::share(std::vector<SheathState> &states) const {
  int count = static_cast<int>(states.size());
  MPI_Bcast(&count, 1, MPI_INT, 0, comm_);
  states.resize(count);
  MPI_Bcast(states.data(), mpi_count(count * sizeof(SheathState)), MPI_BYTE, 0, comm_);
}
void OuterSheath::check(const SheathState &s) const {
  auto copy = s;
  for (int i = 0; i < state_scalars; ++i) require(is_finite(scalars(copy)[i]), "Nonfinite outer sheath state");
  require(s.branch >= 1 && s.branch <= 5 && s.electron_flux >= 0 && s.replaced_flux >= 0 && s.ion_flux >= 0 &&
              s.electron_barrier >= 0 && s.ion_barrier >= 0 && s.edge_bins >= 0 && s.edge_bins <= sheath_table &&
              s.replaced_bins >= 0 && s.replaced_bins <= sheath_table,
          "Invalid outer sheath state");
  if (config_.model == rarefaction)
    require(s.ion_entry_speed > 0 && s.ion_flux > 0 && s.potential < 0 &&
                .5 * config_.ion_mass * s.ion_entry_speed * s.ion_entry_speed / elementary_charge +
                        s.ion_entry_potential - s.potential > 0,
            "Invalid ion inlet of the rarefaction model");
}
void OuterSheath::start() {
  Source surface;
  if (options_.initial_emission_density > 0) {
    surface.density = options_.initial_emission_density * units_.density_m3;
    surface.temperature = options_.initial_emission_temperature * units_.temperature_ev;
  } else {
    // Half-Maxwellian with the number flux and mean temperature that the surfaces emit.
    surface.temperature = emission_energy_ * units_.temperature_ev;
    surface.density = emission_flux_ * units_.density_m3 * std::sqrt(2 * pi * electron_.mass / emission_energy_);
  }
  auto order = options_.initial_branch == "auto" ? options_.initial_order : options_.initial_branch;
  std::replace(order.begin(), order.end(), ',', ' ');
  std::vector<SheathState> found;
  std::string message;
  if (rank_ == 0) {
    if (options_.init_from_profile) {
#ifdef TALUS_SHEATH_MODEL_VERSION
      found.resize(1);
      char text[message_length] = "";
      const int status = talus_sheath_from_wall(&config_, surface.density, surface.temperature,
                                                height_ * units_.factor("length"), order.c_str(), found.data(),
                                                message_length, text);
      message = text;
      if (status) found.clear();
#endif
    } else {
      auto all = roots(surface, config_.model == zhao ? "" : order, message);
      // Zhao lists every type; the first of the order is taken.
      std::istringstream words(config_.model == zhao ? order.empty() ? "A B C" : order : "");
      std::string word;
      if (config_.model != zhao) found = all;
      while (found.empty() && words >> word)
        for (const auto &s : all)
          if (found.empty() && branch_name(s.branch) == word) found.push_back(s);
    }
  }
  share(found);
  if (found.empty() && rank_ == 0) std::cerr << "outer sheath: " << message << std::endl;
  require(!found.empty(), "The outer sheath has no initial zero-current solution for these upstream and emission values");
  check(found.front());
  state_ = found.front();
  started_ = true;
  report_ = Report{};
}

// --- Particles at the plane ------------------------------------------------------------------
bool OuterSheath::returns(int species, double normal_energy, double weight) {
  require(started_, "The outer sheath has not been started");
  const double charge = charge_[species], energy = normal_energy * units_.temperature_ev / std::abs(charge);
  const double barrier = charge < 0 ? state_.electron_barrier : state_.ion_barrier;
  if (charge < 0) {
    // Every crossing belongs to the source, also of an electron that the barrier returns: the
    // outer model divides the source into escaping and returning electrons itself.
    spectrum_[spectrum_bin(edges_, energy)].add(weight);
    ++outgoing_;
  }
  const bool back = options_.barrier_reflection && energy < barrier;
  ++(back ? reflected_ : escaped_)[species];
  return back;
}
double OuterSheath::inflow_flux(int species) const {
  require(started_, "The outer sheath has not been started");
  return (species == options_.electron_species ? state_.electron_flux + state_.replaced_flux : state_.ion_flux) /
         units_.factor("number_flux");
}
V3 OuterSheath::inflow_velocity(int species, const V3 &inward, Random &rng) const {
  const double volt = units_.factor("potential"), velocity = units_.factor("velocity");
  const double potential = state_.potential / volt;
  const bool electrons = species == options_.electron_species;
  const auto &s = electrons ? electron_ : ion_;
  // Speeds along the normal upstream and on the plane. The tangential velocity is kept in between.
  double upstream, arriving;
  if (!electrons) {
    const double mean = dot(ion_.drift, inward), sigma = std::sqrt(normal_temperature(ion_, inward) / ion_.mass);
    upstream = config_.model == rarefaction ? state_.ion_entry_speed / velocity : flux_speed(mean, sigma, rng);
    const double square = upstream * upstream + 2 * (state_.ion_entry_potential / volt - potential) / ion_.mass;
    arriving = square > 0 ? std::sqrt(square) : upstream;
  } else {
    const double temperature = state_.electron_temperature / volt, access = state_.electron_access / volt;
    const double sigma = std::sqrt(temperature / electron_.mass);
    double energy; // upstream, along the normal
    if (state_.replaced_flux > 0 &&
        rng.uniform() * (state_.electron_flux + state_.replaced_flux) < state_.replaced_flux)
      energy = table_energy(state_.replaced_energy.data(), state_.replaced_bin_flux.data(), state_.replaced_bins,
                            -std::numeric_limits<double>::max(), rng) / volt;
    else if (config_.model == crossflow)
      energy = table_energy(state_.edge_energy.data(), state_.edge_flux.data(), state_.edge_bins,
                            state_.electron_access, rng) / volt;
    else if (config_.model == rarefaction)
      energy = std::max(access, -potential) - temperature * std::log(rng.uniform());
    else {
      const double v = truncated_flux_speed(state_.electron_drift / velocity, sigma,
                                            std::sqrt(2 * std::max(0., access) / electron_.mass), rng);
      energy = .5 * electron_.mass * v * v;
    }
    upstream = std::max(1e-6 * sigma, std::sqrt(2 * std::max(0., energy) / electron_.mass));
    arriving = std::sqrt(2 * std::max(1e-12 * temperature, energy + potential) / electron_.mass);
  }
  const auto v = velocity_at_normal_speed(s, inward, upstream, rng);
  return v + (arriving - dot(v, inward)) * inward;
}

// --- Windows ---------------------------------------------------------------------------------
void OuterSheath::filter_field(double window) {
  const double r = options_.field_relaxation;
  if (field_set_) {
    const double deviation = window - field_mean_;
    field_variance_ = r * deviation * deviation + (1 - r) * field_variance_;
    field_mean_ = r * window + (1 - r) * field_mean_;
  } else {
    field_mean_ = window;
    field_set_ = true;
  }
}
double OuterSheath::reference_flux() const {
  // The wind of a rarefaction may leave the box upstream; its ions enter from the edge of the wave.
  return config_.model == rarefaction ? state_.ion_flux : config_.ion_density * config_.ion_speed;
}
// Types to try from the present one: the order in which sheath-model continues its own iteration.
std::string OuterSheath::next_order() const {
  std::vector<std::string> order;
  const auto present = branch_name(state_.branch);
  if (config_.model == finite_column) {
    order = {"A", "B", "C"};
    if (present == "A" && state_.potential < 0) order = {"A", "C", "B"};
  } else if (config_.model == presheath) {
    order = {"A", "B_out", "B_nw", "C"};
    if (present == "A" && state_.potential < 0) order = {"A", "C", "B_out", "B_nw"};
    else if (present == "C") order = {"C", "A", "B_nw", "B_out"};
  } else
    return "";
  auto result = present;
  for (const auto &name : order)
    if (name != present) result += " " + name;
  return result;
}
std::vector<OuterSheath::Row> OuterSheath::scan(const Source &source, const SheathState *frozen,
                                                const std::vector<int> &ks, double reference) const {
  constexpr int width = 6;
  std::vector<double> packed(ks.size() * max_states * width);
  for (std::size_t i = rank_; i < ks.size(); i += size_) {
    std::string message;
    const auto states = states_at(source, state_.potential + step_ * ks[i], frozen, message);
    for (std::size_t j = 0; j < states.size(); ++j) {
      const auto &s = states[j];
      const double row[width]{1, static_cast<double>(s.branch), s.potential, s.path_minimum, s.field,
                              s.current / (elementary_charge * reference)};
      if (std::all_of(row, row + width, [](double x) { return is_finite(x); }))
        std::copy(row, row + width, &packed[(i * max_states + j) * width]);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, packed.data(), mpi_count(packed.size()), MPI_DOUBLE, MPI_SUM, comm_);
  std::vector<Row> rows(ks.size() * max_states);
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const double *p = &packed[i * width];
    rows[i] = {p[0] > 0, static_cast<int>(p[1]), p[2], p[3], p[4], p[5]};
  }
  return rows;
}
struct OuterSheath::Scan {
  std::vector<int> ks;
  std::vector<Row> rows; // max_states per k
  int k(int row) const { return ks[row / max_states]; }
  int valid() const {
    return static_cast<int>(std::count_if(rows.begin(), rows.end(), [](const Row &r) { return r.valid; }));
  }
  // Closest state of one type to a potential; the path minimum separates Type A pieces.
  int nearest(double potential, int branch, double minimum) const {
    int best = -1;
    double distance = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < rows.size(); ++i) {
      if (!rows[i].valid || rows[i].branch != branch) continue;
      const double d = std::abs(rows[i].potential - potential) + 1e-3 * std::abs(rows[i].minimum - minimum);
      if (d < distance) distance = d, best = static_cast<int>(i);
    }
    return best;
  }
};
// Move the potential toward the state that agrees best with both the field below the plane and a
// vanishing current, weighted by their noise.
OuterSheath::Choice OuterSheath::combine(const Source &source, const SheathState *frozen, double reference,
                                         Report &report) {
  const double previous = state_.potential;
  Scan table;
  const auto extend = [&](const std::vector<int> &ks) {
    const auto rows = scan(source, frozen, ks, reference);
    table.ks.insert(table.ks.end(), ks.begin(), ks.end());
    table.rows.insert(table.rows.end(), rows.begin(), rows.end());
  };
  const auto chi2 = [&](const Row &r) {
    const double e = (r.field - field_mean_) / report.sigma_field, j = r.current / report.sigma_current;
    return e * e + j * j;
  };
  const auto smallest = [&]() {
    int best = -1;
    for (std::size_t i = 0; i < table.rows.size(); ++i)
      if (table.rows[i].valid && (best < 0 || chi2(table.rows[i]) < chi2(table.rows[best]))) best = static_cast<int>(i);
    return best;
  };
  const int half = std::max(1, static_cast<int>(std::lround(span_ / step_)));
  int lo = -half, hi = half;
  std::vector<int> ks;
  for (int k = lo; k <= hi; ++k) ks.push_back(k);
  extend(ks);
  int best = smallest();
  // Without any state, widen both ends. With the best state at one end, widen that end.
  while (best < 0 && report.expansions < max_expansions) {
    const int spacing = (hi - lo) / (2 * half);
    ks.clear();
    for (int i = 1; i <= half; ++i) ks.push_back(lo - spacing * i);
    for (int i = 1; i <= half; ++i) ks.push_back(hi + spacing * i);
    lo -= half * spacing;
    hi += half * spacing;
    ++report.expansions;
    extend(ks);
    best = smallest();
  }
  while (best >= 0 && report.expansions < max_expansions) {
    const int at = table.k(best), width = hi - lo, spacing = width / (2 * half);
    if (at != lo && at != hi) break;
    ks.clear();
    for (int i = 1; i <= 2 * half; ++i) ks.push_back(at == lo ? lo - spacing * i : hi + spacing * i);
    (at == lo ? lo : hi) += at == lo ? -width : width;
    ++report.expansions;
    const int before = table.valid();
    extend(ks);
    if (table.valid() == before) break;
    best = smallest();
  }
  if (best < 0) return Choice::none;
  if (report.expansions > 0) {
    // The far part of the scan is coarse: fill the gap around the best state.
    const int at = table.k(best);
    int gap = 0;
    for (const bool above : {false, true}) {
      int nearest = 0;
      for (int k : table.ks) {
        const int d = above ? k - at : at - k;
        if (d > 0 && (nearest == 0 || d < nearest)) nearest = d;
      }
      gap = std::max(gap, nearest);
    }
    ks.clear();
    for (int k = at - gap + 1; k < at + gap; ++k)
      if (std::find(table.ks.begin(), table.ks.end(), k) == table.ks.end()) ks.push_back(k);
    if (!ks.empty()) {
      extend(ks);
      best = smallest();
    }
  }
  const auto target = table.rows[best];
  report.target = target.potential;
  report.chi2 = chi2(target);
  // Re-evaluate one tabulated state in full.
  const auto apply = [&](const Row &row) {
    std::vector<SheathState> found;
    if (rank_ == 0) {
      const auto states = states_at(source, row.potential, frozen, report.message);
      for (const auto &s : states)
        if (s.branch == row.branch && (found.empty() || std::abs(s.path_minimum - row.minimum) <
                                                            std::abs(found.front().path_minimum - row.minimum)))
          found.assign(1, s);
    }
    share(found);
    if (found.empty()) return false;
    check(found.front());
    state_ = found.front();
    report.change = std::abs(state_.potential - previous);
    report.chi_field = (state_.field - field_mean_) / report.sigma_field;
    report.chi_current = state_.current / (elementary_charge * reference) / report.sigma_current;
    return true;
  };
  int present = table.nearest(previous, state_.branch, state_.path_minimum);
  if (present >= 0 && std::abs(table.rows[present].potential - previous) > .5 * step_) present = -1;
  // No outer state explains the observations while the box settles: keep the potential and renew the
  // exchange of particles, but not forever. Held at a wrong potential, the box never comes to match.
  const bool unexplained = options_.combined_max_chi2 > 0 && report.chi2 > options_.combined_max_chi2;
  if (unexplained && held_ < options_.hold_max_windows) {
    ++held_;
    report.action = Action::gated;
    if (present >= 0 && apply(table.rows[present])) return Choice::applied;
    return Choice::keep;
  }
  // While the current at the present potential is far from zero the surface below is still
  // charging, and the current says nothing about the potential: wait, but not forever.
  if (options_.hold_chi_j > 0 && held_ < options_.hold_max_windows && present >= 0 &&
      std::abs(table.rows[present].current) / report.sigma_current > options_.hold_chi_j) {
    ++held_;
    report.action = Action::held;
    return apply(table.rows[present]) ? Choice::applied : Choice::none;
  }
  if (!unexplained) held_ = 0; // otherwise keep moving until a state matches
  double move = options_.potential_relaxation * (target.potential - previous);
  if (max_step_ > 0) move = std::clamp(move, -max_step_, max_step_);
  report.action = Action::combined;
  const int next = table.nearest(previous + move, target.branch, target.minimum);
  return apply(table.rows[next]) ? Choice::applied : Choice::none;
}
bool OuterSheath::update(const Source &source, double reference, Report &report) {
  const bool combined = options_.closure == "combined";
  std::vector<SheathState> found;
  const SheathState *frozen = nullptr;
  if (config_.model == crossflow) {
    // Its states at a given potential keep the exterior of the zero-current solution.
    if (rank_ == 0) found = roots(source, "", report.message);
    share(found);
    if (found.empty()) return false;
    if (found.front().branch != branch_b) frozen = &found.front();
  }
  if (combined && (config_.model != crossflow || frozen)) {
    const auto choice = combine(source, frozen, reference, report);
    if (choice == Choice::applied) return true;
    if (choice == Choice::keep) return false;
  }
  if (config_.model != crossflow) {
    if (rank_ == 0) found = roots(source, next_order(), report.message);
    share(found);
    if (found.empty()) return false;
  }
  const auto closest = std::min_element(found.begin(), found.end(), [&](const auto &a, const auto &b) {
    return std::abs(a.field - field_mean_) < std::abs(b.field - field_mean_);
  });
  check(*closest);
  report.change = std::abs(closest->potential - state_.potential);
  report.action = Action::zero_current;
  report.target = closest->potential;
  state_ = *closest;
  return true;
}
bool OuterSheath::end_step(Field &field, int step, double dt) {
  require(started_, "The outer sheath has not been started");
  field_sum_ += field.plane_flux() / area_;
  if (++window_ < options_.update_interval) return false;
  Report report;
  report.step = step;
  report.seconds = window_ * dt * units_.factor("time");
  filter_field(field_sum_ / window_ * units_.factor("electric_field"));
  const auto global = save(); // window sums over all ranks
  const std::size_t bins = spectrum_.size(), species = charge_.size();
  std::copy(global.counts.end() - 2 * species, global.counts.end() - species, last_escaped_.begin());
  std::copy(global.counts.end() - species, global.counts.end(), last_reflected_.begin());
  std::vector<double> flux(bins);
  for (std::size_t b = 0; b < bins; ++b) {
    WeightSum::Limbs limbs;
    std::copy_n(global.sums.begin() + b * limbs.size(), limbs.size(), limbs.begin());
    flux[b] = WeightSum::from(limbs).value() / (area_ * window_ * dt) * units_.factor("number_flux");
    report.observed_flux += flux[b];
    report.observed_energy += flux[b] * .5 * (edges_[b] + edges_[b + 1]);
  }
  const double observed = report.observed_flux;
  if (observed > 0) report.observed_energy /= observed;
  const double reference = reference_flux(), macros = static_cast<double>(global.counts[outgoing_count]);
  const double r = options_.field_relaxation;
  report.sigma_field = std::max(sigma_, std::sqrt(field_variance_ * r / (2 - r)));
  report.sigma_current = std::max(options_.current_sigma, observed / reference / std::sqrt(std::max(macros, 1.)));
  const double before = state_.potential;
  observed_ = flux;
  if (step < options_.update_start) {
    // The box still relaxes from its initial state: follow the field, leave the plane alone.
    report.action = Action::delayed;
  } else {
    if (have_source_)
      for (std::size_t b = 0; b < bins; ++b)
        flux[b] = options_.source_relaxation * flux[b] + (1 - options_.source_relaxation) * source_[b];
    const bool dark = std::none_of(flux.begin(), flux.end(), [](double x) { return x > 0; });
    Source source;
    source.temperature = emission_energy_ * units_.temperature_ev;
    if (!dark) source.flux = flux;
    bool accepted = false;
    if (dark && config_.model != rarefaction) report.message = "no electron left through the plane in this window";
    else accepted = update(source, reference, report);
    if (accepted) {
      source_ = flux;
      have_source_ = true;
      ++updates_;
    } else {
      if (report.action != Action::gated) report.action = Action::kept;
      report.change = 0;
    }
    if (report.action != Action::combined && report.action != Action::held && rank_ == 0)
      std::cout << "outer sheath step " << step << ": " << action_names[static_cast<int>(report.action)]
                << (accepted || report.message.empty() ? "" : ": " + report.message) << std::endl;
  }
  if (report.sigma_field > 0 && (report.action == Action::delayed || report.action == Action::kept ||
                                 report.action == Action::gated || report.action == Action::zero_current)) {
    report.chi_field = (state_.field - field_mean_) / report.sigma_field;
    report.chi_current = state_.current / (elementary_charge * reference) / report.sigma_current;
  }
  report_ = report;
  window_ = 0;
  field_sum_ = 0;
  outgoing_ = 0;
  spectrum_.assign(bins, WeightSum{});
  escaped_.assign(species, 0);
  reflected_.assign(species, 0);
  if (state_.potential == before) return true;
  field.set_plane_potential(potential());
  return true;
}

// --- Output and checkpoint -------------------------------------------------------------------
void OuterSheath::csv_header(std::ostream &out) {
  out << "step,time,action,updates,window_time,type,potential,potential_change,field_above,field_below,path_minimum,"
         "edge_potential,electron_barrier,electron_density,electron_flux,replaced_flux,ion_flux,outflow,escape_flux,"
         "return_flux,current,observed_outflow,observed_energy,sigma_field,sigma_current,chi_field,chi_current,"
         "target_potential,chi2,scan_expansions,escaped_electrons,returned_electrons,escaped_ions,returned_ions\n";
}
void OuterSheath::csv(std::ostream &out, double time) const {
  const double volt = units_.factor("potential"), field = units_.factor("electric_field"),
               flux = units_.factor("number_flux");
  std::array<std::uint64_t, 4> particles{};
  for (std::size_t i = 0; i < charge_.size(); ++i) {
    particles[charge_[i] < 0 ? 0 : 2] += last_escaped_[i];
    particles[charge_[i] < 0 ? 1 : 3] += last_reflected_[i];
  }
  const auto &r = report_;
  const auto &s = state_;
  out << r.step << ',' << time << ',' << action_names[static_cast<int>(r.action)] << ',' << updates_ << ','
      << r.seconds / units_.factor("time") << ',' << branch_name(s.branch);
  for (double value : {s.potential / volt, r.change / volt, s.field / field, field_mean_ / field, s.path_minimum / volt,
                       s.edge_potential / volt, s.electron_barrier / volt, s.electron_density / units_.density_m3,
                       s.electron_flux / flux, s.replaced_flux / flux, s.ion_flux / flux, s.emitted_flux / flux,
                       s.emitted_escape_flux / flux, s.emitted_return_flux / flux,
                       s.current / (elementary_charge * flux), r.observed_flux / flux, r.observed_energy / volt,
                       r.sigma_field / field, r.sigma_current, r.chi_field, r.chi_current, r.target / volt, r.chi2})
    out << ',' << value;
  out << ',' << r.expansions;
  for (auto value : particles) out << ',' << value;
  out << '\n';
}
void OuterSheath::spectrum_header(std::ostream &out) { out << "step,energy_low,energy_high,flux\n"; }
void OuterSheath::spectrum(std::ostream &out) const {
  const double volt = units_.factor("potential"), flux = units_.factor("number_flux");
  for (std::size_t b = 0; b < observed_.size(); ++b)
    if (observed_[b] > 0)
      out << report_.step << ',' << edges_[b] / volt << ',' << edges_[b + 1] / volt << ',' << observed_[b] / flux << '\n';
}
OuterSheath::Saved OuterSheath::save() const {
  Saved saved;
  saved.counts = {1, state_.branch, state_.edge_bins, state_.replaced_bins, field_set_, have_source_, window_, held_,
                  updates_};
  std::vector<std::uint64_t> events{outgoing_};
  events.insert(events.end(), escaped_.begin(), escaped_.end());
  events.insert(events.end(), reflected_.begin(), reflected_.end());
  MPI_Allreduce(MPI_IN_PLACE, events.data(), mpi_count(events.size()), MPI_UINT64_T, MPI_SUM, comm_);
  saved.counts.insert(saved.counts.end(), events.begin(), events.end());
  auto state = state_;
  saved.values.assign(scalars(state), scalars(state) + state_scalars);
  saved.values.insert(saved.values.end(), {field_sum_, field_mean_, field_variance_});
  const auto append = [&](const auto &table, int count) {
    saved.values.insert(saved.values.end(), table.begin(), table.begin() + count);
  };
  append(state_.edge_energy, state_.edge_bins + 1);
  append(state_.edge_flux, state_.edge_bins);
  append(state_.replaced_energy, state_.replaced_bins + 1);
  append(state_.replaced_bin_flux, state_.replaced_bins);
  append(source_, static_cast<int>(source_.size()));
  for (auto sum : spectrum_) {
    const auto &limbs = sum.limbs();
    saved.sums.insert(saved.sums.end(), limbs.begin(), limbs.end());
  }
  MPI_Allreduce(MPI_IN_PLACE, saved.sums.data(), mpi_count(saved.sums.size()), MPI_UINT64_T, MPI_SUM, comm_);
  return saved;
}
void OuterSheath::restore(const Saved &saved) {
  const std::size_t species = charge_.size(), bins = spectrum_.size();
  constexpr std::size_t limbs = std::tuple_size<WeightSum::Limbs>::value;
  const auto &n = saved.counts;
  require(n.size() == fixed_counts + 2 * species && n[schema_count] == 1 && saved.sums.size() == bins * limbs,
          "Invalid outer sheath checkpoint schema");
  for (auto value : n) require(value >= 0, "Invalid outer sheath checkpoint counters");
  require(n[edge_count] <= sheath_table && n[replaced_count] <= sheath_table &&
              n[window_count] < options_.update_interval,
          "Invalid outer sheath checkpoint counters");
  state_ = SheathState{};
  state_.branch = static_cast<int>(n[branch_count]);
  state_.edge_bins = static_cast<int>(n[edge_count]);
  state_.replaced_bins = static_cast<int>(n[replaced_count]);
  require(saved.values.size() == state_scalars + 5 + 2 * static_cast<std::size_t>(state_.edge_bins + state_.replaced_bins) + bins,
          "Invalid outer sheath checkpoint dimensions");
  for (double value : saved.values) require(is_finite(value), "Nonfinite outer sheath checkpoint value");
  auto next = saved.values.begin();
  const auto take = [&](double *to, std::size_t count) {
    std::copy_n(next, count, to);
    next += static_cast<std::ptrdiff_t>(count);
  };
  take(scalars(state_), state_scalars);
  take(&field_sum_, 1);
  take(&field_mean_, 1);
  take(&field_variance_, 1);
  take(state_.edge_energy.data(), state_.edge_bins + 1);
  take(state_.edge_flux.data(), state_.edge_bins);
  take(state_.replaced_energy.data(), state_.replaced_bins + 1);
  take(state_.replaced_bin_flux.data(), state_.replaced_bins);
  take(source_.data(), bins);
  field_set_ = n[field_set_count];
  have_source_ = n[source_count];
  window_ = static_cast<int>(n[window_count]);
  held_ = static_cast<int>(n[held_count]);
  updates_ = n[updates_count];
  // The window sums are global: rank zero carries them on.
  outgoing_ = rank_ == 0 ? static_cast<std::uint64_t>(n[outgoing_count]) : 0;
  for (std::size_t i = 0; i < species; ++i) {
    escaped_[i] = rank_ == 0 ? static_cast<std::uint64_t>(n[fixed_counts + i]) : 0;
    reflected_[i] = rank_ == 0 ? static_cast<std::uint64_t>(n[fixed_counts + species + i]) : 0;
  }
  for (std::size_t b = 0; b < bins; ++b) {
    WeightSum::Limbs sum{};
    if (rank_ == 0) std::copy_n(saved.sums.begin() + b * limbs, limbs, sum.begin());
    spectrum_[b] = WeightSum::from(sum);
  }
  check(state_);
  started_ = true;
}
} // namespace ps
