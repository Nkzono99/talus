#include "talus/output.hpp"
#include "talus/floating_verification.hpp"
#include <algorithm>
#include <iostream>
#include <map>

namespace ps {
namespace {
void check(bool ok, const char *name, MPI_Comm comm) {
  int good = ok, all = 0;
  MPI_Allreduce(&good, &all, 1, MPI_INT, MPI_MIN, comm);
  require(all != 0, std::string("Physics verification failed: ") + name);
}
void pass(MPI_Comm comm, const char *name) {
  PS_PETSC(PetscPrintf(comm, "PASS %s\n", name));
}
void ledger(const ParticleSet &p) {
  std::array<double, surface_event_count> count{}, charge{};
  for (const auto &face : p.observables.faces)
    for (const auto &s : face.second.species)
      for (int k = 0; k < surface_event_count; ++k) {
        count[k] += s.count[k];
        charge[k] += s.charge[k];
      }
  MPI_Allreduce(MPI_IN_PLACE, count.data(), count.size(), MPI_DOUBLE, MPI_SUM, p.mesh.comm);
  MPI_Allreduce(MPI_IN_PLACE, charge.data(), charge.size(), MPI_DOUBLE, MPI_SUM, p.mesh.comm);
  check(count[absorbed_event] == global_sum(double(p.dielectric_hits + p.electrode_hits), p.mesh.comm) &&
            count[reflected_event] == global_sum(double(p.reflected), p.mesh.comm) &&
            count[secondary_event] + count[photo_event] + count[thermal_event] ==
                global_sum(double(p.emitted), p.mesh.comm) &&
            count[injected_event] == global_sum(double(p.injected), p.mesh.comm) &&
            count[escaped_event] == global_sum(double(p.escaped), p.mesh.comm),
        "surface_event_counts_match_particle_events", p.mesh.comm);
  // Event charges are those of the particles; the surface keeps factor times as much.
  const double carried = p.surface_charge() / p.physics.surface_charging_factor;
  check(std::abs(charge[absorbed_event] - charge[secondary_event] - charge[photo_event] -
                 charge[thermal_event] - carried - global_sum(p.electrode_charge, p.mesh.comm)) < 2e-10 &&
            std::abs(charge[injected_event] - charge[escaped_event] + p.surface_charge() - carried -
                     global_sum(p.external_charge, p.mesh.comm)) < 2e-10,
        "signed_surface_and_external_charge_ledgers", p.mesh.comm);
}
Physics empty_model() {
  Physics model;
  Species e;
  e.name = "electron";
  e.density = 0;
  e.ppc = 0;
  e.macro_weight = 1e-4;
  Species ion = e;
  ion.name = "ion";
  ion.charge = 1;
  model.species = {e, ion};
  model.seed = 902104;
  return model;
}
Mesh slab(MPI_Comm comm, bool solid = false) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return distribute(rank == 0 ? make_slab(4, 0, 1, solid) : RawMesh{}, comm);
}
void place(ParticleSet &p, const V3 &x, const V3 &v, int species, double weight, int count = 1) {
  PetscInt best = std::numeric_limits<PetscInt>::max(), owner;
  int index = -1;
  for (std::size_t ci = 0; ci < p.mesh.cells.size(); ++ci) {
    const auto &c = p.mesh.cells[ci];
    const auto w = c.barycentric(x);
    if (c.material == 1 && *std::min_element(w.begin(), w.end()) >= -1e-12 && c.id < best) {
      best = c.id;
      index = static_cast<int>(ci);
    }
  }
  MPI_Allreduce(&best, &owner, 1, MPIU_INT, MPI_MIN, p.mesh.comm);
  require(owner != std::numeric_limits<PetscInt>::max(), "Physics fixture outside plasma");
  if (best == owner)
    for (int i = 0; i < count; ++i)
      p.particles.push_back(p.create_particle(index, species, x, v, weight));
}
void impact_and_bounce(MPI_Comm comm) {
  auto mesh = slab(comm);
  Field f(mesh);
  for (double mass : {1., 4.})
    for (double dt : {.1, .07}) {
      auto model = empty_model();
      model.species[1].mass = mass;
      ParticleSet p(mesh);
      p.configure(model);
      std::fill(f.electric.begin(), f.electric.end(), V3{0, 0, -1});
      const double distance = .52, acceleration = 1 / mass;
      place(p, {.413, .527, distance}, {}, 1, 1);
      int steps = 0;
      while (p.count() && steps < 100) {
        p.advance(f, dt, ++steps);
        p.finish_step(f);
      }
      // Straight leapfrog drift intersects at tau, not at the parabolic root.
      // K_hit = q E d - m A^2 tau(dt-tau)/2. Include an interior-step hit:
      // checking only d=.5, dt=.1 accidentally removes this O(dt^2) term.
      const double t0 = (steps - 1) * dt;
      const double x0 = distance - .5 * acceleration * t0 * t0;
      const double tau = x0 / (acceleration * (t0 + .5 * dt));
      const double expected = distance - .5 * mass * acceleration * acceleration * tau * (dt - tau);
      check(p.count() == 0 && tau > 0 && tau < dt &&
                std::abs(global_sum(p.absorbed_energy, comm) - expected) < 2e-12,
            "impact_energy_leapfrog_phase_and_mass", comm);
      ledger(p);
    }
  pass(comm, "impact_energy_leapfrog_phase_and_mass");
  auto model = empty_model();
  model.surfaces[20].specular = 1;
  ParticleSet p(mesh);
  p.configure(model);
  std::fill(f.electric.begin(), f.electric.end(), V3{1, 0, 0});
  const double dt = .1, remaining = .06, u = .5;
  const double half = -u + .5 * dt - remaining;
  place(p, {-half * (dt - remaining), .413, .527}, {half + .5 * dt, 0, 0}, 0, 1);
  p.advance(f, dt, 1);
  p.finish_step(f);
  double error = 0;
  for (const auto &a : p.particles) {
    error = finite_max(error, std::abs(a.x[0] - (u * remaining - .5 * remaining * remaining)));
    error = finite_max(error, std::abs(a.v[0] - (u - remaining)));
  }
  check(p.count() == 1 && global_sum(double(p.reflected), comm) == 1 &&
            global_max(error, comm) < 2e-12, "bounce_position_velocity_remaining_kick", comm);
  pass(comm, "bounce_position_velocity_remaining_kick");
}
void reflection_channels(MPI_Comm comm) {
  auto mesh = slab(comm);
  Field f(mesh);
  ParticleSet p(mesh);
  auto model = empty_model();
  auto &law = model.surfaces[20];
  law.specular = .25;
  law.diffuse = .5;
  law.backscatter = .1;
  p.configure(model);
  constexpr int n = 65536;
  place(p, {.1, .5, .6}, {-1, .2, .3}, 0, 1e-4, n);
  p.advance(f, .2, 1);
  p.finish_step(f);
  double spec = 0, back = 0, diffuse = 0, mu = 0, mu2 = 0;
  for (const auto &a : p.particles) {
    if (norm(a.v - V3{1, .2, .3}) < 1e-12) ++spec;
    else if (norm(a.v - V3{1, -.2, -.3}) < 1e-12) ++back;
    else {
      ++diffuse;
      const double c = a.v[0] / norm(a.v);
      mu += c;
      mu2 += c * c;
    }
  }
  spec = global_sum(spec, comm);
  back = global_sum(back, comm);
  diffuse = global_sum(diffuse, comm);
  // Hoeffding + union bound: 4 categories, N=65536, eps=.015 gives
  // P(any false alarm) <= 8 exp(-2 N eps^2) < 1.3e-12.
  check(std::abs(spec / n - .25) < .015 && std::abs(back / n - .1) < .015 &&
            std::abs(diffuse / n - .5) < .015 && std::abs(1. - double(p.count()) / n - .15) < .015,
        "reflection_channel_fractions", comm);
  // Conditional on Ndiff>=28000, mu and mu^2 are in [0,1]. eps=.03 gives
  // <=4 exp(-2*28000*.03^2) < 6e-22. Lambert p(mu)=2mu -> 2/3, 1/2.
  check(diffuse >= 28000 && std::abs(global_sum(mu, comm) / diffuse - 2. / 3) < .03 &&
            std::abs(global_sum(mu2, comm) / diffuse - .5) < .03,
        "lambert_first_and_second_moments", comm);
  pass(comm, "reflection_channel_fractions_and_lambert_moments");
  ledger(p);
}
void see_curve(MPI_Comm comm) {
  auto mesh = slab(comm, true);
  Field f(mesh);
  for (double mass : {1., 4.})
    for (double energy : {.05, .1, .2, .6, 1.5}) {
      ParticleSet p(mesh);
      auto model = empty_model();
      model.species[0].macro_weight = .001;
      model.species[1].mass = mass;
      auto &law = model.surfaces[30];
      law.emitted_species = 0;
      law.yield_max = 2;
      law.yield_peak_energy = .5;
      law.yield_threshold = .1;
      law.secondary_temperature = 1e-8;
      p.configure(model);
      const double speed = std::sqrt(2 * energy / mass);
      place(p, {.123, .234, .4}, {0, 0, -speed}, 1, 1);
      p.advance(f, .1 / speed, 1);
      p.finish_step(f);
      const double x = (energy - .1) / .5;
      const double expected = energy <= .1 ? 0 : 2000 * x * std::exp(1 - x);
      const double births = global_sum(double(p.emitted), comm);
      // One primary: stochastic rounding differs from its analytic mean by <1,
      // independently of the seed. No sampling probability is used here.
      check(std::abs(births - expected) <= 1. + 1e-10 &&
                std::abs(p.surface_charge() - (1 + births * .001)) < 1e-10,
            "see_curve_threshold_peak_tail_mass_and_ledger", comm);
      ledger(p);
    }
  pass(comm, "see_curve_threshold_peak_tail_mass_and_ledger");
}
void charging_factor(MPI_Comm comm) {
  auto mesh = slab(comm, true);
  Field f(mesh); // No field: the particle histories are the same for every factor.
  double surface[2], electrode[2], births[2];
  for (int k = 0; k < 2; ++k) {
    ParticleSet p(mesh);
    auto model = empty_model();
    model.surface_charging_factor = k ? 2.5 : 1;
    model.species[0].macro_weight = .001;
    auto &law = model.surfaces[30];
    law.emitted_species = 0;
    law.photo_flux = 1;
    law.photo_temperature = .01;
    law.yield_max = 2;
    law.yield_peak_energy = .5;
    law.secondary_temperature = .01;
    p.configure(model);
    place(p, {.123, .234, .4}, {0, 0, -1}, 1, 1);  // dielectric
    place(p, {.123, .234, .95}, {0, 0, 1}, 1, .5); // electrode
    p.advance(f, .1, 1);
    p.finish_step(f);
    surface[k] = p.surface_charge();
    electrode[k] = global_sum(p.electrode_charge, comm);
    births[k] = global_sum(double(p.emitted), comm);
    check(std::abs(p.plasma_charge() + surface[k] + electrode[k] -
                   global_sum(p.external_charge, comm) - 1.5) < 1e-10,
          "accelerated charge is accounted as external", comm);
    ledger(p);
  }
  check(births[0] > 100 && births[1] == births[0] && surface[0] > 1.1 &&
            std::abs(surface[1] - 2.5 * surface[0]) < 1e-10,
        "charging factor scales absorption, secondaries and photoemission alike", comm);
  check(std::abs(electrode[0] - .5) < 1e-12 && std::abs(electrode[1] - .5) < 1e-12,
        "charging factor leaves electrodes alone", comm);
  pass(comm, "surface_charging_factor_and_ledgers");
}
void births(MPI_Comm comm) {
  auto mesh = slab(comm);
  Field f(mesh);
  std::fill(f.electric.begin(), f.electric.end(), V3{0, 0, 1});
  auto model = empty_model();
  auto &s = model.species[0];
  s.density = 1;
  s.temperature = {};
  s.drift = {0, 0, -1};
  s.inflow_tags = {11};
  const double dt = .1;
  s.macro_weight = dt / 65536;
  ParticleSet p(mesh);
  p.configure(model);
  p.inject_sources(f, dt, 1);
  double mean = 0, second = 0, face_second = 0;
  for (const auto &a : p.particles) {
    const double u = a.remaining / dt;
    mean += u;
    second += u * u;
    for (double w : mesh.cells[a.cell].barycentric(a.x)) face_second += w * w;
  }
  const double n = p.count();
  // Three bounded statistics; Hoeffding at N>=65000, eps=.015 gives
  // <=6 exp(-2*65000*.015^2)<1.2e-12. Face Dirichlet(1,1,1): sum E[w_i^2]=1/2.
  check(n >= 65000 && std::abs(global_sum(mean, comm) / n - .5) < .015 &&
            std::abs(global_sum(second, comm) / n - 1. / 3) < .015,
        "uniform_birth_times", comm);
  check(std::abs(global_sum(face_second, comm) / n - .5) < .015,
        "uniform_face_barycentric_second_moment", comm);
  p.drift(dt, true, &f);
  p.finish_step(f);
  double closure = 0, vz = 0;
  for (const auto &a : p.particles) {
    closure = finite_max(closure, std::abs(dot(a.v, a.v) - (1 + 2 * (1 - a.x[2]))));
    vz += a.v[2];
  }
  check(p.count() == n && global_max(closure, comm) < 2e-12 &&
            std::abs(global_sum(vz, comm) / n + 1.05) < dt * .015,
        "birth_half_kick_energy_and_mean_velocity", comm);
  pass(comm, "uniform_birth_times_face_sampling_and_birth_energy");
  ledger(p);
}
void photo_emission(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  MeshOptions mo;
  mo.floating_tags = {12};
  auto mesh = distribute(rank == 0 ? floating_shell_mesh(3, {{1, 2}}, 2, {{12, 11}}) : RawMesh{}, comm, mo);
  FieldOptions fo;
  fo.floating[12] = 0;
  Field f(mesh, 1, {}, fo);
  for (int kind = 0; kind < 2; ++kind) {
    ParticleSet p(mesh);
    auto model = empty_model();
    model.floating[12] = 0;
    // Isolate the illumination cosine. The spherical Dirichlet outer shell is
    // opaque to the shadow model; shadow visibility/weighting has separate pit tests.
    model.photo_shadowing = false;
    auto &law = model.surfaces[12];
    law.emitted_species = 0;
    law.light_direction = {.3, -.4, -1};
    law.photo_flux = kind == 0 ? 1 : 0;
    law.thermal_flux = kind == 1 ? 1 : 0;
    law.photo_temperature = .5;
    law.thermal_temperature = 2;
    model.species[0].macro_weight = 1e-6;
    p.configure(model);
    const double dt = .03;
    p.inject_sources(f, dt, 1);
    double expected = 0, faces = 0, dark_births = 0;
    for (const auto &c : mesh.cells)
      for (int face = 0; face < 4; ++face) if (c.boundary[face] == 12) {
        const double cosine = std::max(0., dot(c.outward(face), law.light_direction) / norm(law.light_direction));
        expected += (kind == 0 ? cosine : 1) * c.area(face) * dt / 1e-6;
        ++faces;
        if (kind == 0 && cosine == 0)
          dark_births += p.observables.faces.at(surface_key(c, face)).species[0].count[photo_event];
      }
    expected = global_sum(expected, comm);
    const double n = p.count();
    // Sum of per-face stochastic rounds differs by at most number_of_faces.
    check(std::abs(n - expected) <= global_sum(faces, comm) + 1e-8 &&
              global_sum(dark_births, comm) == 0, "sphere_photo_cosine_and_dark_faces", comm);
    const double temperature = kind == 0 ? .5 : 2;
    const double ratio = global_sum(p.emitted_energy, comm) / (n * 1e-6 * 2 * temperature);
    // Effusive Maxwell K/T ~ Gamma(shape=2). Chernoff at N>=60000,
    // relative eps=.03: P <= exp[-2N(eps-log(1+eps))]
    // + exp[-2N(-eps-log(1-eps))] < 3e-23.
    check(n >= 60000 && std::abs(ratio - 1) < .03,
          "separate_photo_thermal_mean_energy", comm);
    ledger(p);
  }
  pass(comm, "sphere_photo_cosine_and_separate_emission_temperatures");
}
void reservoir_timing_and_temperature(MPI_Comm comm) {
  auto mesh = slab(comm);
  Field f(mesh);
  auto model = empty_model();
  auto &s = model.species[0];
  s.inflow_tags = {11};
  s.inflow_density = 1;
  s.inflow_temperature = V3{};
  s.inflow_drift = V3{0, 0, -2};
  s.inflow_target_density = 1;
  s.macro_weight = .001;
  auto &r = model.reservoirs[11];
  r.density_matched = true;
  r.layer_width = .5;
  r.tau = .5;
  ParticleSet actual(mesh), expected(mesh);
  actual.configure(model);
  expected.configure(model);
  // Empty layer -> I_new=dt/tau=.1. Independently prescribe that multiplier
  // and compare births/trajectories to advance(), which must update BEFORE injection.
  expected.reservoir_feedback.at({11, 0}).log_scale = .1;
  expected.inject_sources(f, .05, 1);
  expected.drift(.05, true, &f);
  expected.finish_step(f);
  actual.advance(f, .05, 1);
  actual.finish_step(f);
  std::map<std::uint64_t, Particle> reference;
  for (const auto &a : expected.particles) reference.emplace(a.id, a);
  bool same = reference.size() == actual.particles.size();
  for (const auto &a : actual.particles) {
    auto b = reference.find(a.id);
    same = same && b != reference.end();
    if (b != reference.end())
      same = same && a.x == b->second.x && a.v == b->second.v && a.random_state == b->second.random_state;
  }
  check(same && actual.count() > 100, "reservoir_uses_current_step_flux_scale", comm);
  pass(comm, "reservoir_uses_current_step_flux_scale");
  model = empty_model();
  const V3 temperatures[2]{{2, 8, 18}, {.5, 1, 2}};
  for (int k = 0; k < 2; ++k) {
    auto &sp = model.species[k];
    sp.mass = k == 0 ? 2 : .5;
    sp.temperature = {30, 40, 50};
    sp.inflow_temperature = temperatures[k];
    sp.inflow_density = 1;
    sp.inflow_drift = V3{};
    sp.inflow_tags = {11};
    sp.macro_weight = std::sqrt(temperatures[k][2] / sp.mass / (2 * pi)) / 65536;
  }
  ParticleSet warm(mesh);
  warm.configure(model);
  warm.inject_sources(f, 1, 2);
  for (int k = 0; k < 2; ++k) {
    double n = 0;
    V3 second{};
    for (const auto &a : warm.particles) if (a.species == k) {
      ++n;
      for (int d = 0; d < 3; ++d) second[d] += a.v[d] * a.v[d];
    }
    n = global_sum(n, comm);
    // Tangential sum(v^2)/(T/m) ~ chi-square(N); normal ~ chi-square(2N).
    // For eps=.07 and N>=65000 the weaker chi-square Chernoff exponent
    // N*(eps-log(1+eps))/2 > 76. Union over 6 components stays <1e-30.
    for (int d = 0; d < 3; ++d) {
      const double exact = temperatures[k][d] / model.species[k].mass * (d == 2 ? 2 : 1);
      check(n >= 65000 && std::abs(global_sum(second[d], comm) / (n * exact) - 1) < .07,
            "per_species_inflow_temperature_moments", comm);
    }
  }
  pass(comm, "per_species_inflow_temperature_moments");
}
void flux_sampler_moments(MPI_Comm comm) {
  // The inflow normal speed x = v.n / sigma has density x exp(-(x-a)^2/2) on x > 0,
  // a = drift.n / sigma. With I_k = int_0^inf x^k exp(-(x-a)^2/2) dx:
  // I_0 = sqrt(pi/2) erfc(-a/sqrt(2)), I_1 = exp(-a^2/2) + a I_0, and integration by parts
  // gives I_{k+1} = a I_k + k I_{k-1}. E[x^m] = I_{m+1} / I_1.
  // N = 200000 independent samples per a; each mean and second moment is checked at
  // 6 standard deviations of the sample average (CLT; all moments of x are finite), a
  // two-sided false-alarm probability of 2e-9 per check and < 1e-7 for all 12 checks.
  const int samples = 200000;
  bool ok = true;
  int stream = 0;
  for (double a : {-2., -.5, 0., .5, 2., 8.}) {
    Species s;
    s.mass = 1;
    s.temperature = {1, 1, 1};
    s.drift = {0, 0, a};
    std::array<double, 6> I{};
    I[0] = std::sqrt(pi / 2) * std::erfc(-a / std::sqrt(2.));
    I[1] = std::exp(-.5 * a * a) + a * I[0];
    for (int k = 1; k < 5; ++k) I[k + 1] = a * I[k] + k * I[k - 1];
    const double m1 = I[2] / I[1], m2 = I[3] / I[1], m4 = I[5] / I[1];
    double s1 = 0, s2 = 0;
    Random rng(20261109, static_cast<std::uint64_t>(++stream));
    for (int i = 0; i < samples; ++i) {
      const double x = incoming_velocity(s, {0, 0, 1}, rng)[2];
      s1 += x;
      s2 += x * x;
    }
    s1 /= samples;
    s2 /= samples;
    const double sd1 = std::sqrt((m2 - m1 * m1) / samples), sd2 = std::sqrt((m4 - m2 * m2) / samples);
    ok = ok && std::abs(s1 - m1) < 6 * sd1 && std::abs(s2 - m2) < 6 * sd2;
  }
  check(ok, "flux_sampler_first_and_second_moments", comm);
  pass(comm, "flux_sampler_first_and_second_moments");
}
void warm_start_policy(MPI_Comm comm) {
  for (const char *prefix : {"a3_", "exterior_a3_"}) {
    KSP solver;
    PS_PETSC(KSPCreate(comm, &solver));
    PS_PETSC(KSPSetOptionsPrefix(solver, prefix));
    PS_PETSC(KSPSetType(solver, KSPPREONLY));
    configure_initial_guess(solver, true);
    PetscBool nonzero;
    PS_PETSC(KSPGetInitialGuessNonzero(solver, &nonzero));
    check(!nonzero, "preonly_has_zero_initial_guess", comm);
    PS_PETSC(KSPSetType(solver, KSPCG));
    configure_initial_guess(solver, true);
    PS_PETSC(KSPGetInitialGuessNonzero(solver, &nonzero));
    check(nonzero, "iterative_production_uses_warm_start", comm);
    const std::string option = "-" + std::string(prefix) + "ksp_initial_guess_nonzero";
    PS_PETSC(PetscOptionsSetValue(nullptr, option.c_str(), "false"));
    PS_PETSC(KSPSetFromOptions(solver));
    configure_initial_guess(solver, true);
    PS_PETSC(KSPGetInitialGuessNonzero(solver, &nonzero));
    check(!nonzero, "explicit_cold_start_is_preserved", comm);
    PS_PETSC(KSPSetType(solver, KSPPREONLY));
    PS_PETSC(PetscOptionsSetValue(nullptr, option.c_str(), "true"));
    bool rejected = false;
    try { configure_initial_guess(solver, true); }
    catch (const std::exception &e) { rejected = std::string(e.what()).find(option) != std::string::npos; }
    PS_PETSC(PetscOptionsClearValue(nullptr, option.c_str()));
    PS_PETSC(KSPDestroy(&solver));
    check(rejected, "explicit_preonly_warm_start_rejected", comm);
  }
  pass(comm, "solver_initial_guess_policy");
}
// Electrons and ions of density 4 (plasma frequency 2, Debye length 1/2) in a periodic unit cube.
void numerical_heating(MPI_Comm comm) {
  const double dt = .05, weight = .005;
  const int n = 8, steps = 3000, skip = 200;
  int rank;
  MPI_Comm_rank(comm, &rank);
  MeshOptions options;
  options.periodic = {1, 1, 1};
  auto mesh = distribute(rank == 0 ? make_slab(n, 0, 1, false) : RawMesh{}, comm, options);
  Field field(mesh, 1, {});
  auto model = empty_model();
  for (auto &s : model.species) {
    s.density = 4;
    s.ppc = 1;
    s.macro_weight = weight;
  }
  model.species[1].mass = 100;
  const double expected = heating_rate(model.species[0], 1, 2 * 4 * weight, n * n, dt) * (steps - skip) * dt;
  ParticleSet p(mesh);
  p.initialize(model);
  p.deposit(field);
  field.solve();
  double start = 0;
  for (int step = 1; step <= steps; ++step) {
    p.advance(field, dt, step);
    p.deposit(field);
    field.solve();
    p.finish_step(field);
    if (step == skip) start = p.kinetic_energy() + field.energy();
  }
  const double measured = (p.kinetic_energy() + field.energy() - start) / (1.5 * 4);
  PS_PETSC(PetscPrintf(comm, "NUMERICAL_HEATING measured=%.6g expected=%.6g\n", measured, expected));
  check(measured > .3 * expected && measured < 2 * expected, "numerical_heating_rate", comm);
  pass(comm, "numerical_heating_rate");
}
} // namespace
void verify_physics(MPI_Comm comm) {
  impact_and_bounce(comm);
  reflection_channels(comm);
  see_curve(comm);
  charging_factor(comm);
  births(comm);
  photo_emission(comm);
  reservoir_timing_and_temperature(comm);
  flux_sampler_moments(comm);
  warm_start_policy(comm);
  numerical_heating(comm);
  pass(comm, "analytic_physics");
}
} // namespace ps
