#include "talus/output.hpp"
#include "talus/state_io.hpp"
#include <algorithm>
#include <functional>
#include <iomanip>
#include <sstream>

namespace ps {
namespace {
constexpr int plane_tag = 77, wall_tag = 20;
constexpr double width = 1.5, area = width * width; // of the box and its plane
constexpr double density_m3 = 8.7e6, temperature_ev = 12, photo_temperature = 2.2 / temperature_ev;

// Integral over [from, to] by the midpoint rule.
double integral(double from, double to, const std::function<double(double)> &f) {
  constexpr int n = 200000;
  const double h = (to - from) / n;
  double sum = 0;
  for (int i = 0; i < n; ++i) sum += f(from + (i + .5) * h);
  return h * sum;
}
struct Moments {
  double count = 0, sum = 0, square = 0;
  void add(double x) { ++count, sum += x, square += x * x; }
  // Distance of the mean from its expectation in standard errors.
  double error(double expected) const {
    const double mean = sum / count;
    return std::abs(mean - expected) / std::sqrt(std::max(1e-300, (square / count - mean * mean) / count));
  }
};
void verify_sampler() {
  Random rng(9127);
  double worst = 0;
  for (const auto &[mean, lower] : {std::pair<double, double>{.3, 0}, {.3, .5}, {.3, 2.5}, {-.3, 1}, {2, .5}, {2, 3.5}}) {
    const double top = std::max(mean, lower) + 12;
    const auto density = [m = mean](double x) { return x * std::exp(-.5 * (x - m) * (x - m)); };
    const double norm0 = integral(lower, top, density);
    const double first = integral(lower, top, [&](double x) { return x * density(x); }) / norm0;
    const double second = integral(lower, top, [&](double x) { return x * x * density(x); }) / norm0;
    Moments speed, energy;
    for (int i = 0; i < 100000; ++i) {
      const double x = truncated_flux_speed(1.7 * mean, 1.7, 1.7 * lower, rng) / 1.7;
      require(x >= lower * (1 - 1e-14), "Truncated flux sampler returned a speed below its limit");
      speed.add(x);
      energy.add(x * x);
    }
    worst = finite_max(worst, std::max(speed.error(first), energy.error(second)));
  }
  require(worst < 4.5, "Truncated flux sampler moments failed");
  PS_PETSC(PetscPrintf(PETSC_COMM_WORLD, "PASS sheath_sampler largest_moment_error=%.3g standard_errors\n", worst));
}

struct Setup {
  Mesh mesh;
  FieldOptions options;
  Physics physics;
};
Setup setup(MPI_Comm comm) {
  Setup s;
  int rank;
  MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? make_slab(4, 0, 1, false) : RawMesh{};
  for (auto &face : raw.faces) face.second = face.second == 11 ? plane_tag : wall_tag;
  for (auto &point : raw.points) point = width * point;
  MeshOptions options;
  options.periodic = {1, 1, 0};
  options.reservoir_tags = {plane_tag};
  s.mesh = distribute(std::move(raw), comm, options);
  s.options.reservoir_tags = {plane_tag};
  s.options.reservoir_potential[plane_tag] = 0;
  s.options.plane_tag = plane_tag;
  Species electron, ion;
  electron.name = "electron";
  electron.ppc = 0;
  electron.macro_weight = 1e-3;
  electron.drift = {.1, 0, -.32};
  electron.inflow_tags = {plane_tag};
  ion = electron;
  ion.name = "ion";
  ion.charge = 1;
  ion.mass = 1836;
  ion.temperature = {.5, .5, .5};
  s.physics.species = {electron, ion};
  SurfaceLaw law;
  law.emitted_species = 0;
  law.photo_flux = 1.2;
  law.photo_temperature = photo_temperature;
  s.physics.surfaces[wall_tag] = law;
  s.physics.photo_shadowing = false;
  s.physics.reservoirs[plane_tag].outer_sheath = true;
  auto &sheath = s.physics.sheath;
  sheath.reference_density_m3 = density_m3;
  sheath.reference_temperature_ev = temperature_ev;
  sheath.update_interval = 2;
  const double volt = CaseUnits(density_m3, temperature_ev).factor("potential");
  sheath.scan_span = .06 / volt;
  sheath.scan_step = .02 / volt;
  return s;
}
// The field below the plane is set by a charge in the box, whose other boundaries are insulating.
void set_charge(ParticleSet &particles, Field &field, double charge) {
  particles.particles.clear();
  const auto &m = particles.mesh;
  if (m.rank == 0 && charge != 0)
    particles.particles.push_back(particles.create_particle(0, charge > 0, m.cells[0].center(), {}, std::abs(charge)));
  particles.deposit(field);
  field.solve();
}
void verify_plane(MPI_Comm comm) {
  auto s = setup(comm);
  Field field(s.mesh, 1, {}, s.options);
  ParticleSet particles(s.mesh);
  s.physics.reservoirs[plane_tag].outer_sheath = false;
  particles.initialize(s.physics);
  double error = 0;
  for (std::size_t ci = 0; ci < s.mesh.cells.size(); ++ci)
    for (int i = 0; i < 3; ++i) {
      const auto id = static_cast<double>(s.mesh.cells[ci].id);
      particles.particles.push_back(particles.create_particle(ci, (i + s.mesh.cells[ci].id) % 3 == 0, s.mesh.cells[ci].center(), {},
                                                              1e-3 * (1 + std::sin(id + i))));
    }
  const double charge = particles.plasma_charge();
  std::vector<double> first;
  for (const double potential : {0., -.7, 1.3}) {
    field.set_plane_potential(potential);
    particles.deposit(field);
    field.solve();
    // Gauss's law holds exactly for the nodal balance, whatever the resolution.
    error = finite_max(error, std::abs(field.plane_flux() - charge));
    if (first.empty()) first = field.potential;
    for (std::size_t i = 0; i < first.size(); ++i)
      error = finite_max(error, std::abs(field.potential[i] - first[i] - potential));
  }
  error = global_max(error, comm);
  require(std::abs(charge) > .01 && error < 1e-9, "Plane potential or plane flux failed");
  PS_PETSC(PetscPrintf(comm, "PASS sheath_plane charge=%.6g error=%.3g\n", charge, error));
}

// Particles that enter must carry the number flux and the energies of the outer state. The
// expectation is a quadrature over the upstream distribution in physical units.
void verify_inflow(const OuterSheath &sheath, const Physics &physics, const char *name) {
  const auto &s = sheath.state();
  const auto &c = sheath.config();
  const CaseUnits units(physics.sheath.reference_density_m3, physics.sheath.reference_temperature_ev);
  const double e = 1.602176634e-19, volt = units.factor("potential");
  const double sigma = std::sqrt(e * s.electron_temperature / c.electron_mass);
  const double lowest = std::sqrt(2 * e * std::max(0., s.electron_access) / c.electron_mass);
  double flux = 0, energy = 0; // electrons, 1/(m^2 s) and eV on the plane
  if (c.model == 1) {
    for (int i = 0; i < s.edge_bins; ++i) {
      const double low = std::max(s.electron_access, s.edge_energy[i]), high = s.edge_energy[i + 1];
      if (high <= low) continue;
      const double part = s.edge_flux[i] * (high - low) / (high - s.edge_energy[i]);
      flux += part;
      energy += part * .5 * (low + high);
    }
  } else {
    const double drift = c.model == 2 ? 0 : s.electron_drift;
    const auto density = [&](double v) {
      const double x = (v - drift) / sigma;
      return v * s.electron_density / (std::sqrt(2 * pi) * sigma) * std::exp(-.5 * x * x);
    };
    const double top = std::max(lowest, drift) + 12 * sigma;
    flux = integral(lowest, top, density);
    energy = integral(lowest, top, [&](double v) { return .5 * c.electron_mass * v * v / e * density(v); });
  }
  // Electrons that turned in the outer region come back with a table of their own.
  double returned = 0, returned_energy = 0;
  for (int i = 0; i < s.replaced_bins; ++i) {
    returned += s.replaced_bin_flux[i];
    returned_energy += s.replaced_bin_flux[i] * .5 * (s.replaced_energy[i] + s.replaced_energy[i + 1]);
  }
  if (returned > 0) energy += flux * s.replaced_flux / s.electron_flux * returned_energy / returned;
  energy = energy / (flux * (1 + s.replaced_flux / s.electron_flux)) + s.potential;
  const double flux_error = std::abs(sheath.inflow_flux(0) * units.factor("number_flux") / (flux + s.replaced_flux) - 1);
  Random rng(5521);
  Moments electrons, ions, tangential;
  const V3 inward{0, 0, -1};
  double slowest = std::numeric_limits<double>::max();
  for (int i = 0; i < 40000; ++i) {
    const auto v = sheath.inflow_velocity(0, inward, rng), w = sheath.inflow_velocity(1, inward, rng);
    require(v[2] < 0 && w[2] < 0, "Outer sheath inflow leaves the box");
    electrons.add(.5 * v[2] * v[2] * volt);
    slowest = std::min(slowest, .5 * v[2] * v[2] * volt);
    tangential.add(v[0]);
    ions.add(.5 * physics.species[1].mass * w[2] * w[2] * volt);
  }
  const auto &ion = physics.species[1];
  const double u = -ion.drift[2], spread = std::sqrt(ion.temperature[2] / ion.mass);
  double ion_energy = .5 * c.ion_mass * s.ion_entry_speed * s.ion_entry_speed / e;
  if (c.model != 2) {
    const auto density = [&](double v) { return v * std::exp(-.5 * (v - u) * (v - u) / (spread * spread)); };
    const double low = std::max(0., u - 12 * spread), top = u + 12 * spread;
    ion_energy = .5 * ion.mass * volt * integral(low, top, [&](double v) { return v * v * density(v); }) /
                 integral(low, top, density);
  }
  ion_energy += s.ion_entry_potential - s.potential;
  const double ion_error = c.model == 2 ? std::abs(ions.sum / ions.count / ion_energy - 1) * 1e6 : ions.error(ion_energy);
  const double access = returned > 0 ? std::min(s.electron_access, s.replaced_energy[0]) : s.electron_access;
  const double threshold = std::max(0., access + s.potential);
  require(flux_error < 1e-6 && electrons.error(energy) < 4.5, std::string("Outer sheath electron inflow failed: ") + name);
  require(slowest >= threshold * (1 - 1e-9) - 1e-9 && tangential.error(physics.species[0].drift[0]) < 4.5,
          std::string("Outer sheath electron inflow energies failed: ") + name);
  require(ion_error < 4.5, std::string("Outer sheath ion inflow failed: ") + name);
  PS_PETSC(PetscPrintf(PETSC_COMM_WORLD, "PASS sheath_inflow %s type=%s potential_V=%.6g flux_error=%.2g\n", name,
                       sheath_branches[s.branch - 1], s.potential, flux_error));
}
void verify_models(MPI_Comm comm) {
  for (const char *model : {"crossflow", "rarefaction", "finite_column", "presheath"}) {
    auto s = setup(comm);
    s.physics.sheath.outer_model = model;
    if (std::string(model) == "finite_column") s.physics.sheath.column_height = 4;
    if (std::string(model) == "rarefaction") { // low sun: slower than sound, and little emission
      for (auto &species : s.physics.species) species.drift[2] = -.01;
      s.physics.surfaces.at(wall_tag).photo_flux = .1;
    }
    ParticleSet particles(s.mesh);
    particles.initialize(s.physics);
    particles.sheath->start();
    verify_inflow(*particles.sheath, particles.physics, model);
  }
  // Strong emission in a dense wind: some electrons turn in the outer region of the presheath and
  // are replaced. They are few; raise them to the flux of the wind to see their distribution.
  auto s = setup(comm);
  auto &sheath = s.physics.sheath;
  sheath.outer_model = "presheath";
  sheath.initial_branch = "B_out";
  sheath.reference_density_m3 = 2e7;
  sheath.reference_temperature_ev = 4;
  sheath.init_from_profile = false;
  sheath.initial_emission_density = 45;
  sheath.initial_emission_temperature = .55;
  for (auto &species : s.physics.species)
    species.drift[2] = -4e5 / CaseUnits(2e7, 4).factor("velocity");
  s.physics.species[1].temperature = {2.5, 2.5, 2.5};
  ParticleSet particles(s.mesh);
  particles.initialize(s.physics);
  particles.sheath->start();
  auto saved = particles.sheath->save();
  constexpr int electron_flux = 13, replaced_flux = 14; // in SheathState, from potential on
  require(particles.sheath->state().replaced_flux > 0 &&
              saved.values[replaced_flux] == particles.sheath->state().replaced_flux,
          "The presheath state has no replaced electrons");
  saved.values[replaced_flux] = saved.values[electron_flux];
  particles.sheath->restore(saved);
  verify_inflow(*particles.sheath, particles.physics, "presheath_replaced");
}

// Outflow of a half-Maxwellian through the plane during one step, dealt to the ranks in turn.
void cross(OuterSheath &sheath, const Mesh &mesh, const OuterSheath::Source &source, double dt, WeightSum *total) {
  const CaseUnits units(density_m3, temperature_ev);
  const auto &edges = sheath.edges();
  for (std::size_t b = 0; b + 1 < edges.size(); ++b) {
    const double weight = source.flux[b] / units.factor("number_flux") * dt * area;
    if (weight == 0) continue;
    if (total) total[b].add(weight);
    if (static_cast<int>(b % mesh.size) != mesh.rank) continue;
    const double energy = .5 * (edges[b] + edges[b + 1]);
    const bool back = sheath.returns(0, energy / temperature_ev, weight);
    require(back == (energy < sheath.state().electron_barrier), "Outer sheath barrier failed");
  }
}
void verify_window(MPI_Comm comm, const std::string &directory) {
  auto s = setup(comm);
  const CaseUnits units(density_m3, temperature_ev);
  s.physics.sheath.init_from_profile = false; // start as if the plane itself emitted the source below
  s.physics.sheath.initial_emission_density = 2e7 / density_m3;
  s.physics.sheath.initial_emission_temperature = 2.2 / temperature_ev;
  Field field(s.mesh, 1, {}, s.options);
  ParticleSet particles(s.mesh);
  particles.initialize(s.physics);
  auto &sheath = *particles.sheath;
  sheath.start();
  field.set_plane_potential(sheath.potential());
  verify_inflow(sheath, particles.physics, "zhao");
  require(sheath.returns(1, 100, 1) == (100 * temperature_ev < sheath.state().ion_barrier), "Ion barrier failed");

  // The plane sees a source; its zero-current solution is the fixed point of the coupling.
  OuterSheath::Source source;
  source.temperature = 2.2;
  source.density = 2e7;
  const auto &edges = sheath.edges();
  const double emitted = source.density * std::sqrt(source.temperature * 1.602176634e-19 / (2 * pi * sheath.config().electron_mass));
  for (std::size_t b = 0; b + 1 < edges.size(); ++b)
    source.flux.push_back(emitted * (std::exp(-edges[b] / source.temperature) - std::exp(-edges[b + 1] / source.temperature)));
  std::string message;
  auto roots = sheath.roots(source, "A", message);
  require(!roots.empty(), "No zero-current solution for the verification source: " + message);
  const auto root = roots.front();
  require(std::abs(root.current) < 1e-6 * 1.602176634e-19 * root.electron_flux, "Zero-current solution carries a current");
  const auto at = sheath.states_at(source, root.potential, nullptr, message);
  double agreement = 1e300;
  for (const auto &state : at)
    if (state.branch == root.branch) agreement = std::min(agreement, std::abs(state.field / root.field - 1));
  require(agreement < 1e-4, "States at the zero-current potential do not contain the zero-current solution");

  const double dt = .02, charge = area * root.field / units.factor("electric_field");
  int step = 0;
  std::vector<WeightSum> serial(source.flux.size());
  const auto window = [&](OuterSheath &target, ParticleSet &p, Field &f, double q, bool sum) {
    for (bool ended = false; !ended;) {
      cross(target, p.mesh, source, dt, sum ? serial.data() : nullptr);
      set_charge(p, f, q);
      if (sum && target.save().counts[6] == 1) {
        // Mid-window, and the same sums on any number of ranks.
        const auto saved = target.save();
        std::size_t next = 0;
        for (auto &expected : serial)
          for (const auto limb : expected.limbs()) require(saved.sums[next++] == limb, "Window sums depend on the ranks");
      }
      ended = target.end_step(f, ++step, dt);
    }
  };
  for (int i = 0; i < 2; ++i) window(sheath, particles, field, charge, i == 0);
  const auto &report = sheath.report();
  const auto settled = sheath.state();
  const double miss = std::abs(sheath.state().potential - root.potential), grid = .02;
  require(report.action == OuterSheath::Action::combined && miss < 1.01 * grid && report.chi2 < 2 &&
              std::abs(report.observed_flux / emitted - 1) < 1e-3 && std::abs(sheath.inner_field() / root.field - 1) < 1e-6,
          "The coupling does not stay on the zero-current solution");
  set_charge(particles, field, charge);
  double top = 0;
  for (const auto &c : s.mesh.cells)
    for (int f = 0; f < 4; ++f)
      if (c.boundary[f] == plane_tag)
        for (int i = 0; i < 4; ++i)
          if (i != f) top = finite_max(top, std::abs(field.potential[c.node[i]] - sheath.potential()));
  require(global_max(top, comm) < 1e-10, "The field solve does not use the potential of the plane");
  PS_PETSC(PetscPrintf(comm, "PASS sheath_window potential_V=%.6g zero_current_V=%.6g chi2=%.3g\n",
                       sheath.state().potential, root.potential, report.chi2));

  // Without a matching outer state the plane waits for the given number of windows, then moves.
  auto strict = s;
  strict.physics.sheath.combined_max_chi2 = 1e-9;
  strict.physics.sheath.hold_max_windows = 2;
  Field strict_field(strict.mesh, 1, {}, strict.options);
  ParticleSet strict_particles(strict.mesh);
  strict_particles.initialize(strict.physics);
  auto &waiting = *strict_particles.sheath;
  waiting.start();
  strict_field.set_plane_potential(waiting.potential());
  const double before = waiting.potential();
  const int unchanged = step;
  for (int i = 0; i < 4; ++i) {
    const double last = waiting.potential();
    window(waiting, strict_particles, strict_field, 1.2 * charge, false);
    require(i < 2 ? waiting.report().action == OuterSheath::Action::gated && waiting.potential() == before
                  : waiting.report().action == OuterSheath::Action::combined && waiting.potential() != last,
            "The plane must wait while no outer state matches, and only for the given number of windows");
    require(waiting.report().chi_field != 0 && waiting.report().chi_current != 0,
            "Every window reports how far the outer state is from the box");
  }
  step = unchanged;
  PS_PETSC(PetscPrintf(comm, "PASS sheath_wait potential_V=%.6g from %.6g\n", waiting.state().potential,
                       before * temperature_ev));

  // A checkpoint in the middle of a window continues with the same bits.
  cross(sheath, s.mesh, source, dt, nullptr);
  set_charge(particles, field, 1.2 * charge);
  require(!sheath.end_step(field, ++step, dt), "Checkpoint must fall inside a window");
  RunState run;
  run.step = step;
  run.dt = dt;
  run.physics = particles.physics;
  run.field = s.options;
  run.initial_charge = particles.plasma_charge();
  const auto path = directory + "/sheath.h5";
  write_state(s.mesh, field, particles, run, path);
  const auto saved = read_run_state(path, comm);
  const auto restored_mesh = read_mesh_state(path, comm);
  auto options = saved.field;
  options.reservoir_potential[plane_tag] = 0;
  options.plane_tag = plane_tag;
  Field restored_field(restored_mesh, 1, {}, options);
  ParticleSet restored(restored_mesh);
  restored.configure(saved.physics);
  restore_state(path, restored, restored_field);
  restored_field.set_plane_potential(restored.sheath->potential());
  // With the multigrid preconditioner on several ranks, PETSc need not repeat a solve to
  // the last digit, even for two fields built alike. One rank does.
  int ranks = 1;
  MPI_Comm_size(comm, &ranks);
  const auto same = [&](const char *when, double tolerance) {
    const auto a = sheath.save(), b = restored.sheath->save();
    std::ostringstream difference;
    difference << std::setprecision(3);
    if (a.counts != b.counts) difference << " counts";
    if (a.sums != b.sums) difference << " window";
    if (a.values.size() != b.values.size()) difference << " tables";
    else
      for (std::size_t i = 0; i < a.values.size(); ++i)
        if (!(std::abs(b.values[i] - a.values[i]) <= tolerance * std::max(1., std::abs(a.values[i]))))
          difference << " value " << i << " by " << b.values[i] - a.values[i];
    require(difference.str().empty(), std::string("Outer sheath checkpoint differs ") + when + ":" + difference.str());
  };
  same("after reading", 0);
  const int resumed = step;
  window(sheath, particles, field, 1.2 * charge, false);
  step = resumed;
  window(*restored.sheath, restored, restored_field, 1.2 * charge, false);
  same("after the window", ranks > 1 ? 1e-12 : 0);
  // A stronger field below: the plane must move toward states with a stronger field.
  require(report.action == OuterSheath::Action::combined && sheath.state().field > settled.field &&
              sheath.state().potential != settled.potential && report.chi_field < 0,
          "The plane did not follow the field below it");
  PS_PETSC(PetscPrintf(comm, "PASS sheath_checkpoint potential_V=%.6g\n", sheath.state().potential));
}
// The particle loop: probes at the plane, and the plasma that enters in one step.
void verify_particles(MPI_Comm comm) {
  auto s = setup(comm);
  s.physics.surfaces.clear();
  s.physics.sheath.init_from_profile = false;
  s.physics.sheath.initial_emission_density = 2e7 / density_m3;
  s.physics.sheath.initial_emission_temperature = 2.2 / temperature_ev;
  for (auto &species : s.physics.species) species.macro_weight = 1e-5;
  Field field(s.mesh, 1, {}, s.options);
  ParticleSet particles(s.mesh);
  particles.initialize(s.physics);
  auto &sheath = *particles.sheath;
  sheath.start();
  field.set_plane_potential(sheath.potential());
  particles.deposit(field);
  field.solve();
  std::fill(field.electric.begin(), field.electric.end(), V3{});
  const double barrier = sheath.state().electron_barrier / temperature_ev, dt = .05;
  require(barrier > 1e-3, "The verification state has no electron barrier");
  // The tangential energy alone would pass the barrier. It must not count.
  const double slow = std::sqrt(2 * .8 * barrier), fast = std::sqrt(2 * 1.2 * barrier), side = std::sqrt(8 * barrier);
  std::vector<std::uint64_t> returned, escaped;
  for (std::size_t ci = 0; ci < s.mesh.cells.size(); ++ci) {
    const auto &c = s.mesh.cells[ci];
    for (int face = 0; face < 4; ++face) {
      if (c.boundary[face] != plane_tag) continue;
      const auto middle = (1. / 3) * (c.x[(face + 1) % 4] + c.x[(face + 2) % 4] + c.x[(face + 3) % 4]);
      const auto inside = c.center() - middle;
      for (const double speed : {slow, fast}) {
        // Close enough to cross after 0.4 of the step.
        const auto near = middle + (.4 * speed * dt / std::abs(inside[2])) * inside;
        const auto p = particles.create_particle(ci, 0, near, {side, 0, speed}, 1e-5);
        (speed == slow ? returned : escaped).push_back(p.id);
        particles.particles.push_back(p);
      }
    }
  }
  const double probes = global_sum(static_cast<double>(returned.size()), comm);
  const auto gather = [&](const std::vector<std::uint64_t> &ids) {
    int count = static_cast<int>(ids.size());
    std::vector<int> counts(s.mesh.size), offsets(s.mesh.size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
    for (int r = 1; r < s.mesh.size; ++r) offsets[r] = offsets[r - 1] + counts[r - 1];
    std::vector<std::uint64_t> all(offsets.back() + counts.back());
    MPI_Allgatherv(ids.data(), count, MPI_UINT64_T, all.data(), counts.data(), offsets.data(), MPI_UINT64_T, comm);
    std::sort(all.begin(), all.end());
    return all;
  };
  const auto back = gather(returned), away = gather(escaped);
  particles.advance(field, dt, 1);
  double found = 0, wrong = 0;
  std::array<double, 2> entered{};
  for (const auto &p : particles.particles) {
    if (std::binary_search(away.begin(), away.end(), p.id)) ++wrong;
    else if (std::binary_search(back.begin(), back.end(), p.id)) {
      ++found;
      if (norm(p.v - V3{side, 0, -slow}) > 1e-12) ++wrong;
    } else
      entered[p.species] += p.weight;
  }
  found = global_sum(found, comm);
  require(global_sum(wrong, comm) == 0 && found == probes,
          "The barrier must return slow electrons with their normal velocity reversed, and pass fast ones");
  double error = 0;
  for (int i = 0; i < 2; ++i)
    error = finite_max(error, std::abs(global_sum(entered[i], comm) / (sheath.inflow_flux(i) * area * dt) - 1));
  require(error < .02, "The injected flux differs from the outer state");
  PS_PETSC(PetscPrintf(comm, "PASS sheath_particles probes=%g inflow_error=%.2g\n", 2 * probes, error));
}
void verify_zero_current(MPI_Comm comm) {
  auto s = setup(comm);
  s.physics.sheath.closure = "zero_current";
  s.physics.sheath.update_interval = 1;
  s.physics.sheath.barrier_reflection = false;
  Field field(s.mesh, 1, {}, s.options);
  ParticleSet particles(s.mesh);
  particles.initialize(s.physics);
  auto &sheath = *particles.sheath;
  sheath.start();
  if (s.mesh.rank == 0) require(!sheath.returns(0, 1e-6, .04 * area), "barrier_reflection = false returned a particle");
  set_charge(particles, field, 0);
  require(sheath.end_step(field, 1, .02) && sheath.report().action == OuterSheath::Action::zero_current &&
              std::abs(sheath.report().chi_current) < 1e-6, "The zero_current closure failed");
  PS_PETSC(PetscPrintf(comm, "PASS sheath_zero_current potential_V=%.6g\n", sheath.state().potential));
}
} // namespace
void verify_sheath(MPI_Comm comm, const std::string &directory) {
  require(OuterSheath::available(), "This build has no outer sheath model (TALUS_SHEATH_MODEL)");
  verify_sampler();
  verify_plane(comm);
  verify_models(comm);
  verify_particles(comm);
  verify_zero_current(comm);
  verify_window(comm, directory);
  PS_PETSC(PetscPrintf(comm, "SHEATH VERIFICATIONS PASSED\n"));
}
} // namespace ps
