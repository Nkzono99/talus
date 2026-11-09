#include "plasmasim/mesh.hpp"

namespace ps {
// One out-of-line scalar path avoids different vectorized transcendental/FMA
// rounding in the root vertex loop and in the distributed tetrahedron loop.
V3 detail::slab_point(int i, int j, int k, int n, double amplitude, double grading,
                      bool dielectric) {
  const double x = double(i) / n, y = double(j) / n, s = 2. * k / n - 1;
  const double h = .35 + amplitude * std::sin(pi * x) * std::sin(pi * y);
  return {x, y,
          dielectric ? h + (s < 0 ? -h : 1 - h) * std::pow(std::abs(s), grading) : double(k) / n};
}
} // namespace ps
