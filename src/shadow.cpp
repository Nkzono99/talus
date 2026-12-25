#include "talus/shadow.hpp"
#include "talus/distributed.hpp"
#include "talus/parallel.hpp"
#include "talus/particles.hpp"
#include <algorithm>
#include <iostream>

namespace ps {
namespace {
constexpr auto no_face = std::numeric_limits<std::uint64_t>::max();
double direction_norm(const V3 &v) { return std::hypot(v[0], v[1], v[2]); }
bool box_hit(const V3 &lo, const V3 &hi, const V3 &x, const V3 &d, double end, double eps) {
  double begin = 0;
  for (int k = 0; k < 3; ++k) {
    if (d[k] == 0) {
      if (x[k] < lo[k] - eps || x[k] > hi[k] + eps) return false;
    } else {
      double a = (lo[k] - eps - x[k]) / d[k], b = (hi[k] + eps - x[k]) / d[k];
      if (a > b) std::swap(a, b);
      begin = std::max(begin, a);
      end = std::min(end, b);
      if (end < begin) return false;
    }
  }
  return true;
}
bool triangle_hit(const ShadowTriangle &t, const V3 &x, const V3 &d, double end, double eps) {
  const auto e1 = t.x[1] - t.x[0], e2 = t.x[2] - t.x[0], h = cross(d, e2);
  const double det = dot(e1, h);
  // Relative angular tolerance, independent of triangle area or coordinate offset.
  if (std::abs(det) <= 16 * std::numeric_limits<double>::epsilon() * norm(e1) * norm(e2))
    return false;
  const auto s = x - t.x[0], q = cross(s, e1);
  const double u = dot(s, h) / det, v = dot(d, q) / det;
  constexpr double edge = 64 * std::numeric_limits<double>::epsilon();
  if (u < -edge || v < -edge || u + v > 1 + edge) return false;
  const double distance = dot(e2, q) / det;
  return distance > eps && distance <= end;
}
} // namespace
ShadowTriangle shadow_triangle(const Cell &c, int face) {
  std::array<int, 3> vertices{};
  int j = 0;
  for (int i = 0; i < 4; ++i) if (i != face) vertices[j++] = i;
  std::sort(vertices.begin(), vertices.end(), [&](int a, int b) { return c.vertex[a] < c.vertex[b]; });
  ShadowTriangle t;
  for (int i = 0; i < 3; ++i) t.x[i] = c.x[vertices[i]];
  t.key = surface_key(c, face);
  return t;
}
ShadowGeometry::ShadowGeometry(std::vector<ShadowTriangle> triangles, V3 lower, V3 upper,
                               std::array<int, 3> periodic)
    : triangles_(std::move(triangles)), lower_(lower), extent_(upper - lower), periodic_(periodic),
      tolerance_(64 * std::numeric_limits<double>::epsilon() * norm(extent_)) {
  for (int k = 0; k < 3; ++k)
    require(is_finite(extent_[k]) && extent_[k] > 0, "Invalid photo shadow domain bounds");
  require(!periodic_[2], "-photo_shadowing requires a nonperiodic vertical (z) direction");
  for (auto &t : triangles_)
    for (auto &x : t.x) x = x - lower_;
  nodes_.reserve(triangles_.size() / 2 + 1);
  if (!triangles_.empty()) build(0, triangles_.size());
}
std::size_t ShadowGeometry::build(std::size_t begin, std::size_t end) {
  Node node;
  node.begin = begin; node.end = end;
  node.lower.fill(std::numeric_limits<double>::infinity());
  node.upper.fill(-std::numeric_limits<double>::infinity());
  V3 center_lo = node.lower, center_hi = node.upper;
  for (auto i = begin; i < end; ++i) {
    const auto &t = triangles_[i];
    for (int k = 0; k < 3; ++k) {
      for (const auto &x : t.x) {
        node.lower[k] = std::min(node.lower[k], x[k]);
        node.upper[k] = std::max(node.upper[k], x[k]);
      }
      const double center = (t.x[0][k] + t.x[1][k] + t.x[2][k]) / 3;
      center_lo[k] = std::min(center_lo[k], center);
      center_hi[k] = std::max(center_hi[k], center);
    }
  }
  const auto index = nodes_.size();
  nodes_.push_back(node);
  if (end - begin > 8) {
    const auto span = center_hi - center_lo;
    const int axis = std::max_element(span.begin(), span.end()) - span.begin();
    const auto mid = begin + (end - begin) / 2;
    std::nth_element(triangles_.begin() + begin, triangles_.begin() + mid, triangles_.begin() + end,
        [axis](const auto &a, const auto &b) {
          const double ac = a.x[0][axis] + a.x[1][axis] + a.x[2][axis];
          const double bc = b.x[0][axis] + b.x[1][axis] + b.x[2][axis];
          return ac == bc ? a.key < b.key : ac < bc;
        });
    build(begin, mid);
    const auto right = build(mid, end);
    nodes_[index].right = right;
  }
  return index;
}
bool ShadowGeometry::blocked(std::size_t index, const V3 &x, const V3 &d, double end,
                              std::uint64_t exclude) const {
  const auto &node = nodes_[index];
  if (!box_hit(node.lower, node.upper, x, d, end, tolerance_)) return false;
  if (node.right)
    return blocked(index + 1, x, d, end, exclude) || blocked(node.right, x, d, end, exclude);
  for (auto i = node.begin; i < node.end; ++i)
    if (triangles_[i].key != exclude && triangle_hit(triangles_[i], x, d, end, tolerance_))
      return true;
  return false;
}
bool ShadowGeometry::visible(V3 x, const V3 &direction, std::uint64_t emitting_face) const {
  const double length = direction_norm(direction);
  require(is_finite(length) && length > 0, "Shadow ray requires a finite nonzero direction");
  V3 d;
  for (int k = 0; k < 3; ++k) d[k] = direction[k] / length;
  // A horizontal ray on a fully periodic path has no finite escape condition.
  bool can_exit = false;
  for (int k = 0; k < 3; ++k) can_exit = can_exit || (!periodic_[k] && d[k] != 0);
  require(can_exit, "-photo_shadowing: horizontal light has no exit through periodic boundaries");
  x = x - lower_;
  auto exclude = emitting_face;
  while (true) {
    std::array<double, 3> crossing;
    crossing.fill(std::numeric_limits<double>::infinity());
    for (int k = 0; k < 3; ++k)
      if (d[k] != 0) crossing[k] = std::max(0., ((d[k] > 0 ? extent_[k] : 0.) - x[k]) / d[k]);
    const int exit = std::min_element(crossing.begin(), crossing.end()) - crossing.begin();
    const double end = crossing[exit];
    // A wall in the exit plane itself blocks. Its distance and end differ by round-off, which grows
    // for a grazing ray; nothing but such a wall lies beyond end.
    if (!nodes_.empty() && blocked(0, x, d, end + tolerance_ / std::abs(d[exit]), exclude)) return false;
    // At a domain corner an open/top exit takes precedence over lateral wrapping.
    for (int k = 0; k < 3; ++k)
      if (!periodic_[k] && crossing[k] <= end) return true;
    x = x + end * d;
    for (int k = 0; k < 3; ++k)
      if (crossing[k] <= end) x[k] = d[k] > 0 ? 0 : extent_[k];
    // Other periodic images of the emitting face are real occluders.
    exclude = no_face;
  }
}
double ShadowGeometry::lit_fraction(const ShadowTriangle &face, const V3 &d, int samples) const {
  require(samples >= 1 && samples <= 1048577, "-photo_shadow_samples must be in [1,1048577]");
  const auto e1 = face.x[1] - face.x[0], e2 = face.x[2] - face.x[0];
  int lit = visible(face.x[0] + (1. / 3) * e1 + (1. / 3) * e2, d, face.key);
  // Equal-area Duffy map of a fixed Hammersley set: one stratum per u,
  // bit-reversed v strata. Midpoints avoid samples on triangle edges.
  const auto n = static_cast<unsigned>(samples - 1);
  unsigned strata = 1;
  while (strata < n) strata *= 2;
  for (unsigned i = 0; i < n; ++i) {
    unsigned reversed = 0, bits = i;
    for (unsigned m = strata; m > 1; m >>= 1) { reversed = 2 * reversed + (bits & 1); bits >>= 1; }
    const double a = std::sqrt((i + .5) / n), b = (reversed + .5) / strata;
    lit += visible(face.x[0] + (a * (1 - b)) * e1 + (a * b) * e2, d, face.key);
  }
  return static_cast<double>(lit) / samples;
}
std::size_t ShadowGeometry::bytes() const {
  return triangles_.capacity() * sizeof(ShadowTriangle) + nodes_.capacity() * sizeof(Node);
}
void configure_photo_shadowing(ParticleSet &p) {
  const auto &m = p.mesh;
  for (auto &entry : p.observables.faces) entry.second.lit_fraction = 1;
  bool active = false;
  for (const auto &e : p.physics.surfaces)
    active = active || (e.second.photo_flux > 0 && direction_norm(e.second.light_direction) > 0);
  if (!p.physics.photo_shadowing || !active) return;
  require(!m.options.periodic[2], "-photo_shadowing requires a nonperiodic vertical (z) direction");
  for (const auto &e : p.physics.surfaces) {
    if (e.second.photo_flux == 0 || direction_norm(e.second.light_direction) == 0) continue;
    bool can_exit = false;
    for (int k = 0; k < 3; ++k)
      can_exit = can_exit || (!m.options.periodic[k] && e.second.light_direction[k] != 0);
    require(can_exit, "-photo_shadowing: horizontal light has no exit through periodic boundaries");
  }
  const double start = MPI_Wtime();
  std::vector<ShadowTriangle> local;
  for (const auto &c : m.cells)
    for (int face = 0; face < 4; ++face) {
      const int tag = c.boundary[face];
      if (tag <= 0 || tag == 40 || (tag == 30 && c.material != 1) || p.physics.reservoir(tag)) continue;
      auto t = shadow_triangle(c, face);
      // The top is the end of the optical domain, even if electrically Dirichlet.
      bool top = true;
      for (const auto &x : t.x)
        top = top && std::abs(x[2] - m.upper[2]) <= 32 * std::numeric_limits<double>::epsilon() *
                                                     std::max(norm(m.upper - m.lower), std::abs(m.upper[2]));
      if (!top) local.push_back(t);
    }
  auto triangles = allgather_records(local, m.comm);
  std::vector<ShadowTriangle>().swap(local);
  const double gathered = MPI_Wtime();
  ShadowGeometry geometry(std::move(triangles), m.lower, m.upper, m.options.periodic);
  const double built = MPI_Wtime();
  struct Face { ShadowTriangle triangle; V3 toward_source; double *fraction; };
  std::vector<Face> faces;
  for (const auto &c : m.cells)
    for (int face = 0; face < 4; ++face) {
      if (!observable_face(c, face)) continue;
      const auto law = p.physics.surface(c.boundary[face]);
      if (law.photo_flux == 0 || direction_norm(law.light_direction) == 0) continue;
      auto &value = p.observables.faces.at(surface_key(c, face)).lit_fraction;
      V3 incident;
      for (int k = 0; k < 3; ++k) incident[k] = law.light_direction[k] / direction_norm(law.light_direction);
      if (dot(c.outward(face), incident) <= 0) { value = 0; continue; }
      faces.push_back({shadow_triangle(c, face), -1. * incident, &value});
    }
  parallel_for(faces.size(), [&](std::size_t i) {
    const auto &f = faces[i];
    *f.fraction = geometry.lit_fraction(f.triangle, f.toward_source, p.physics.photo_shadow_samples);
  });
  const double ray_seconds = global_max(MPI_Wtime() - built, m.comm);
  const double build_seconds = global_max(built - gathered, m.comm);
  const double gather_seconds = global_max(gathered - start, m.comm);
  const double count = global_sum(static_cast<double>(faces.size()), m.comm);
  if (!m.rank)
    std::cout << "photo_shadowing triangles=" << geometry.triangle_count()
              << " bvh_bytes_per_rank=" << geometry.bytes() << " sampled_faces=" << count
              << " samples=" << p.physics.photo_shadow_samples << " gather_seconds=" << gather_seconds
              << " build_seconds=" << build_seconds << " ray_seconds=" << ray_seconds << '\n';
}
} // namespace ps
