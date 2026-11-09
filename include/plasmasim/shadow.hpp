#pragma once
#include "mesh.hpp"

namespace ps {
struct ParticleSet;
// One opaque face, identified in the base periodic image. Coordinates are global.
struct ShadowTriangle {
  std::array<V3, 3> x{};
  std::uint64_t key = 0;
};
ShadowTriangle shadow_triangle(const Cell &, int face);
// Immutable median-split BVH. Periodic rays traverse successive base-box segments;
// images are never materialized. All distances are computed relative to lower.
class ShadowGeometry {
  struct Node {
    V3 lower{}, upper{};
    std::size_t begin = 0, end = 0, right = 0;
  };
  std::vector<ShadowTriangle> triangles_;
  std::vector<Node> nodes_;
  V3 lower_, extent_;
  std::array<int, 3> periodic_;
  double tolerance_;
  std::size_t build(std::size_t begin, std::size_t end);
  bool blocked(std::size_t node, const V3 &, const V3 &, double distance,
               std::uint64_t exclude) const;
public:
  ShadowGeometry(std::vector<ShadowTriangle>, V3 lower, V3 upper, std::array<int, 3> periodic);
  bool visible(V3 origin, const V3 &toward_source, std::uint64_t emitting_face) const;
  double lit_fraction(const ShadowTriangle &, const V3 &toward_source, int samples) const;
  std::size_t bytes() const;
  std::size_t triangle_count() const { return triangles_.size(); }
};
void configure_photo_shadowing(ParticleSet &);
void verify_shadowing(MPI_Comm);
} // namespace ps
