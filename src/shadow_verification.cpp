#include "talus/shadow.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <iostream>
#include <iomanip>

namespace ps {
namespace {
void check(bool pass, const char *message, MPI_Comm comm) {
  int good = pass;
  MPI_Allreduce(MPI_IN_PLACE, &good, 1, MPI_INT, MPI_MIN, comm);
  require(good, std::string("Shadow verification failed: ") + message);
}
void quad(std::vector<ShadowTriangle> &v, V3 a, V3 b, V3 c, V3 d) {
  const auto key = v.size();
  v.push_back({{a, b, c}, key});
  v.push_back({{a, c, d}, key + 1});
}
void box(std::vector<ShadowTriangle> &v, V3 lo, V3 hi) {
  for (int axis = 0; axis < 3; ++axis)
    for (double side : {lo[axis], hi[axis]}) {
      const int u = (axis + 1) % 3, w = (axis + 2) % 3;
      V3 a = lo, b = lo, c = hi, d = lo;
      a[axis] = b[axis] = c[axis] = d[axis] = side;
      b[u] = c[u] = hi[u]; d[w] = hi[w];
      quad(v, a, b, c, d);
    }
}
double plane(const ShadowGeometry &g, V3 lo, V3 hi, V3 direction, MPI_Comm comm) {
  int rank, size;
  MPI_Comm_rank(comm, &rank); MPI_Comm_size(comm, &size);
  constexpr int n = 32;
  double lit = 0;
  for (int i = rank; i < n * n; i += size) {
    const double x = lo[0] + (hi[0] - lo[0]) * (i % n) / n;
    const double y = lo[1] + (hi[1] - lo[1]) * (i / n) / n;
    const double dx = (hi[0] - lo[0]) / n, dy = (hi[1] - lo[1]) / n, z = lo[2];
    std::vector<ShadowTriangle> q;
    quad(q, {x,y,z}, {x+dx,y,z}, {x+dx,y+dy,z}, {x,y+dy,z});
    for (auto &t : q) {
      t.key = std::numeric_limits<std::uint64_t>::max();
      lit += g.lit_fraction(t, direction, 65) * dx * dy / 2;
    }
  }
  return global_sum(lit, comm);
}
void analytic(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  std::vector<ShadowTriangle> b;
  box(b, {.8,.8,0}, {1.2,1.2,.5});
  ShadowGeometry obstacle(b, {0,0,0}, {2,2,2}, {});
  const double shadow = 4 - plane(obstacle, {0,0,0}, {2,2,0}, {1,.5,1}, comm);
  const double exact = .4 * .4 + .5 * (.4 + .5 * .4);
  check(std::abs(shadow - exact) < .003, "box analytic projected shadow area", comm);

  std::vector<ShadowTriangle> walls;
  quad(walls, {0,0,0}, {1,0,0}, {1,0,.5}, {0,0,.5});
  quad(walls, {0,1,0}, {1,1,0}, {1,1,.5}, {0,1,.5});
  quad(walls, {0,0,0}, {0,1,0}, {0,1,.5}, {0,0,.5});
  quad(walls, {1,0,0}, {1,1,0}, {1,1,.5}, {1,0,.5});
  ShadowGeometry pit(walls, {0,0,0}, {1,1,2}, {});
  const double slot = plane(pit, {0,0,0}, {1,1,0}, {1.2,0,1}, comm);
  const double dark = plane(pit, {0,0,0}, {1,1,0}, {3,0,1}, comm);
  const double square = plane(pit, {0,0,0}, {1,1,0}, {.7,.4,1}, comm);
  check(std::abs(slot - .4) < .002 && dark == 0 && std::abs(square - .52) < .002,
        "slot W=1 D=.5 and square pit projected aperture", comm);

  // Walls in the sides of the box, on a grid whose lengths are not exact in binary.
  std::vector<ShadowTriangle> sides;
  constexpr int cells = 10;
  constexpr double h = .7, width = cells * h;
  for (int i = 0; i < cells; ++i)
    for (int k = 0; k < cells; ++k) {
      const double a = i * h, b = (i + 1) * h, low = k * h, high = (k + 1) * h;
      for (double s : {0., width}) {
        quad(sides, {s,a,low}, {s,b,low}, {s,b,high}, {s,a,high});
        quad(sides, {a,s,low}, {b,s,low}, {b,s,high}, {a,s,high});
      }
    }
  ShadowGeometry closed(sides, {0,0,0}, {width,width,width}, {});
  bool enclosed = true;
  for (const V3 &d : {V3{1,0,1}, V3{-1,0,1}, V3{1,.3,1}, V3{-.3,-1,.9}})
    enclosed = enclosed && plane(closed, {0,0,0}, {width,width,0}, d, comm) == 0;
  const double opening = plane(closed, {0,0,0}, {width,width,0}, {1,0,3}, comm) / (width * width);
  check(enclosed && std::abs(opening - 2. / 3) < .002, "side walls of the box block every ray that meets them", comm);

  // Thin wall has a 0.6-long shadow wrapping across x=0. Light crosses many
  // empty images before reaching z=top; a high floating panel checks distant images.
  std::vector<ShadowTriangle> wall;
  quad(wall, {.2,0,0}, {.2,1,0}, {.2,1,.1}, {.2,0,.1});
  ShadowGeometry periodic(wall, {0,0,0}, {1,1,2}, {{1,1,0}});
  const double periodic_lit = plane(periodic, {0,0,0}, {1,1,0}, {6,0,1}, comm);
  std::vector<ShadowTriangle> images;
  for (int k = -1; k <= 13; ++k)
    quad(images, {.2+k,0,0}, {.2+k,1,0}, {.2+k,1,.1}, {.2+k,0,.1});
  ShadowGeometry unrolled(images, {-1,0,0}, {14,1,2}, {});
  const double unrolled_lit = plane(unrolled, {0,0,0}, {1,1,0}, {6,0,1}, comm);
  check(std::abs(periodic_lit - .4) < .002 && periodic_lit == unrolled_lit,
        "periodic boundary shadow equals unrolled analytic value", comm);
  std::vector<ShadowTriangle> panel;
  quad(panel, {0,0,1}, {.2,0,1}, {.2,1,1}, {0,1,1});
  ShadowGeometry distant(panel, {0,0,0}, {1,1,2}, {{1,1,0}});
  check(!distant.visible({.05,.5,0}, {3,0,1}, 100) &&
         distant.visible({.5,.5,0}, {3,0,1}, 100), "occluder after three periodic wraps", comm);
  for (auto &t : panel) for (auto &x : t.x) x[2] = 3;
  ShadowGeometry above(panel, {0,0,0}, {1,1,2}, {{1,1,0}});
  check(above.visible({.05,.5,0}, {3,0,1}, 100), "occluders above domain top do not exist", comm);
  ShadowGeometry open(wall, {0,0,0}, {1,1,2}, {});
  check(open.visible({.9,.5,0}, {6,0,1}, 100), "nonperiodic open side is an escape", comm);
  const ShadowTriangle tilted{{{{0,0,.8},{1,0,.3},{0,1,.8}}}, 999};
  ShadowGeometry self_image({tilted}, {0,0,0}, {1,1,2}, {{1,1,0}});
  check(!self_image.visible({1./3,1./3, .8-.5/3}, {1,0,.1},999),
        "emitting face is excluded only in its original image", comm);
  bool rejected = false;
  try { periodic.visible({.5,.5,.5}, {1,0,0}, 100); } catch (const std::runtime_error &) { rejected = true; }
  check(rejected, "horizontal fully periodic ray has explicit validation", comm);

  // All vertices on the unit sphere; octahedral subdivision gives convex facets.
  std::vector<ShadowTriangle> sphere;
  for (double x : {-1.,1.}) for (double y : {-1.,1.}) for (double z : {-1.,1.})
    sphere.push_back({{{{x,0,0},{0,y,0},{0,0,z}}}, sphere.size()});
  for (int level = 0; level < 3; ++level) {
    std::vector<ShadowTriangle> refined;
    for (const auto &t : sphere) {
      std::array<V3,3> mid;
      for (int k = 0; k < 3; ++k) { const auto v = t.x[k] + t.x[(k+1)%3]; mid[k] = (1/norm(v))*v; }
      for (int k = 0; k < 3; ++k)
        refined.push_back({{{t.x[k],mid[k],mid[(k+2)%3]}}, refined.size()});
      refined.push_back({mid, refined.size()});
    }
    sphere = std::move(refined);
  }
  ShadowGeometry globe(sphere, {-2,-2,-2}, {2,2,2}, {});
  const V3 sun{.3,.4,1};
  bool unchanged = true;
  int daylight = 0, night = 0;
  for (const auto &t : sphere) {
    auto normal = cross(t.x[1]-t.x[0], t.x[2]-t.x[0]);
    if (dot(normal,t.x[0]) < 0) normal = -1.*normal;
    if (dot(normal,sun) > 0) {
      ++daylight;
      unchanged = unchanged && globe.lit_fraction(t,sun,65) == 1;
    } else {
      ++night;
      unchanged = unchanged && std::max(0.,dot(normal,sun)) == 0;
    }
  }
  check(unchanged && daylight > 0 && night > 0, "convex sphere sunlit unchanged and night zero", comm);
  if (!rank)
    std::cout << std::setprecision(17) << "PASS shadow_analytic box=" << shadow << " exact=" << exact
              << " slot=" << slot << " square=" << square << " dark=" << dark
              << " periodic=" << periodic_lit << " unrolled=" << unrolled_lit
              << " sphere_day_faces=" << daylight << '\n';
}
void distributed(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  // A 1x1x1 box, ground z=.25, central rectangular pit floor z=0, width=.5.
  auto raw = rank == 0 ? make_slab(8, 0, 1, false) : RawMesh{};
  for (auto &c : raw.cells) {
    V3 center{};
    for (auto v : c.v) center = center + .25 * raw.points[v];
    const bool pit = center[0] > .25 && center[0] < .75 && center[1] > .25 && center[1] < .75;
    c.material = center[2] < (pit ? .125 : .375) ? 2 : 1;
  }
  auto m = distribute(std::move(raw), comm, {{1,1,0}});
  Physics model;
  Species e; e.name = "electron"; e.ppc = 0; e.density = 0; e.macro_weight = 1e-5;
  model.species = {e};
  model.photo_shadow_samples = 257;
  auto &law = model.surfaces[30];
  law.emitted_species = 0; law.photo_flux = 1; law.light_direction = {-1,0,-1};
  ParticleSet p(m); p.configure(model);
  double floor = 0, full = 0;
  std::uint64_t fingerprint = 0;
  bool good = sizeof(Particle) == 112;
  for (const auto &c : m.cells) for (int f = 0; f < 4; ++f) {
    if (!observable_face(c,f) || c.boundary[f] != 30) continue;
    const auto t = shadow_triangle(c,f);
    const double lit = p.observables.faces[p.observables.index(c, f)].lit_fraction;
    good = good && lit >= 0 && lit <= 1;
    fingerprint ^= (t.key + 1) * 0x9e3779b97f4a7c15ULL * (1 + std::llround(257 * lit));
    bool is_floor = true;
    for (auto x : t.x) is_floor = is_floor && std::abs(x[2]-.125) < 1e-12;
    if (is_floor) { floor += c.area(f)*lit; full += c.area(f); }
  }
  floor = global_sum(floor,comm); full = global_sum(full,comm);
  MPI_Allreduce(MPI_IN_PLACE,&fingerprint,1,MPI_UINT64_T,MPI_BXOR,comm);
  check(good && std::abs(full-.25) < 1e-12 && std::abs(floor-.125) < .001,
        "global occluder gather and local floor fractions",comm);
  Field field(m);
  p.inject_sources(field, .001, 1);
  std::uint64_t births = 0;
  for (const auto &a : p.particles) births ^= a.id * 0x9e3779b97f4a7c15ULL ^ a.random_state[0];
  MPI_Allreduce(MPI_IN_PLACE,&births,1,MPI_UINT64_T,MPI_BXOR,comm);
  const auto count = p.count();
  check(count > 0, "photoelectron births exercise shadowed emission",comm);
  // A face gets floor/ceil of Gamma*A*cos(theta)*lit*dt/w, with exact zero
  // on dark faces. Increasing counts makes a missing fractional multiplier
  // observable without a probabilistic tolerance or a lucky rounding draw.
  auto flux_model = model;
  flux_model.species[0].macro_weight /= 128;
  ParticleSet flux(m); flux.configure(flux_model);
  flux.inject_sources(field, .001, 1);
  good = true;
  for (const auto &c : m.cells) for (int f = 0; f < 4; ++f) {
    if (!observable_face(c, f) || c.boundary[f] != 30) continue;
    const auto entry = flux.observables.index(c, f);
    const double cosine = std::max(0., dot(c.outward(f), law.light_direction) / norm(law.light_direction));
    const double expected = c.area(f) * cosine * flux.observables.faces[entry].lit_fraction * .001 / flux.physics.species[0].macro_weight;
    const double actual = flux.observables.total[flux.observables.row(entry, 0)].count[photo_event];
    good = good && std::abs(actual - expected) <= 1. + 1e-10 && (expected > 0 || actual == 0);
  }
  check(good, "shadow_lit_fraction_weights_actual_births", comm);
  model.photo_shadowing = false;
  ParticleSet old(m); old.configure(model);
  good = true;
  for (const auto &face : old.observables.faces) good = good && face.lit_fraction == 1;
  check(good, "explicit opt-out retains uniform visibility",comm);
  if (!rank) std::cout << "PASS shadow_distributed floor=" << floor << " analytic=.125 fingerprint="
                       << fingerprint << " births=" << count << " birth_fingerprint=" << births << '\n';
}
void sphere_emission(MPI_Comm comm) {
  int rank; MPI_Comm_rank(comm, &rank);
  auto raw = rank == 0 ? make_slab(8,0,1,false) : RawMesh{};
  for (auto &x : raw.points) x = 4.*x - V3{2,2,2};
  for (auto &c : raw.cells) {
    V3 center{};
    for (auto v : c.v) center = center + .25*raw.points[v];
    c.material = std::max({std::abs(center[0]),std::abs(center[1]),std::abs(center[2])}) < 1 ? 2 : 1;
  }
  for (auto &x : raw.points) {
    const double s = std::max({std::abs(x[0]),std::abs(x[1]),std::abs(x[2])}), r = norm(x);
    if (r > 0) x = (s <= 1 ? s/r : (2-s)/r + 2*(s-1)/s)*x;
  }
  for (auto &f : raw.faces) {
    bool bottom = true;
    for (auto v : f.first) bottom = bottom && raw.points[v][2] == -2;
    f.second = bottom ? 10 : 50;
  }
  auto m = distribute(std::move(raw),comm);
  Physics model;
  Species e; e.name="electron"; e.ppc=0; e.density=0; e.macro_weight=1e-4;
  model.species={e};
  auto &law=model.surfaces[30];
  law.photo_flux=1; law.emitted_species=0; law.light_direction={-.3,-.4,-1};
  ParticleSet shaded(m); shaded.configure(model);
  model.photo_shadowing=false;
  ParticleSet old(m); old.configure(model);
  bool good=true;
  for (const auto &c:m.cells) for (int f=0; f<4; ++f)
    if (observable_face(c,f) && c.boundary[f]==30)
      good = good && shaded.observables.faces[shaded.observables.index(c,f)].lit_fraction ==
                        (dot(c.outward(f),law.light_direction)>0 ? 1. : 0.);
  Field field(m);
  shaded.inject_sources(field,.01,1); old.inject_sources(field,.01,1);
  good = good && shaded.particles.size()==old.particles.size();
  for (std::size_t i=0; good && i<shaded.particles.size(); ++i) {
    const auto &a=shaded.particles[i], &b=old.particles[i];
    good = a.id==b.id && a.random_state==b.random_state && a.x==b.x && a.v==b.v;
  }
  check(good,"sphere cosine-only and shadowed births are identical",comm);
  const auto count=shaded.count();
  check(count>0,"sphere has sunlit births",comm);
  if (!rank) std::cout << "PASS shadow_sphere_emission births=" << count << '\n';
}
} // namespace
void verify_shadowing(MPI_Comm comm) {
  analytic(comm);
  distributed(comm);
  sphere_emission(comm);
  int rank; MPI_Comm_rank(comm,&rank);
  if (!rank) std::cout << "PHOTO SHADOW VERIFICATIONS PASSED\n";
}
} // namespace ps
