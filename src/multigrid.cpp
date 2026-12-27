#include "talus/multigrid.hpp"
#include "talus/random.hpp"
#include <algorithm>
#include <numeric>

namespace ps {
namespace {
// Position on the Hilbert curve of a point of a lattice with 2^20 points along each axis
// (J. Skilling, AIP Conf. Proc. 707, 381, 2004).
std::uint64_t curve_position(std::array<std::uint32_t, 3> x) {
  constexpr int bits = 20;
  for (std::uint32_t q = 1u << (bits - 1); q > 1; q >>= 1)
    for (auto &value : x) {
      const std::uint32_t low = q - 1;
      if (value & q) x[0] ^= low;
      else {
        const std::uint32_t swapped = (x[0] ^ value) & low;
        x[0] ^= swapped;
        value ^= swapped;
      }
    }
  for (int i = 1; i < 3; ++i) x[i] ^= x[i - 1];
  std::uint32_t flip = 0;
  for (std::uint32_t q = 1u << (bits - 1); q > 1; q >>= 1)
    if (x[2] & q) flip ^= q - 1;
  std::uint64_t position = 0;
  for (int b = bits - 1; b >= 0; --b)
    for (const auto value : x) position = position << 1 | (((value ^ flip) >> b) & 1);
  return position;
}
// Scales the matrix to a unit diagonal: S A S. Returns S.
std::vector<double> scale_diagonal(SparseRows &a) {
  std::vector<double> scale(a.rows());
  for (int i = 0; i < a.rows(); ++i) {
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k)
      if (a.column[k] == i && a.value[k] > 0) scale[i] = 1 / std::sqrt(a.value[k]);
    require(scale[i] > 0, "The multigrid preconditioner needs a positive diagonal");
  }
  for (int i = 0; i < a.rows(); ++i)
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) a.value[k] *= scale[i] * scale[a.column[k]];
  return scale;
}
// Lanczos iteration. It finds the largest eigenvalue within a few steps to the accuracy that a
// smoother needs.
double largest_eigenvalue(const SparseRows &a) {
  const int n = a.rows(), steps = std::min(20, n);
  std::vector<double> v(n), last(n), w(n), alpha, beta;
  auto rng = Random::initial_count(0, 0);
  for (auto &value : v) value = rng.uniform() - .5;
  const auto normalize = [&](std::vector<double> &x) {
    const double length = std::sqrt(std::inner_product(x.begin(), x.end(), x.begin(), 0.));
    if (length > 0) for (auto &value : x) value /= length;
    return length;
  };
  normalize(v);
  for (int step = 0; step < steps; ++step) {
    for (int i = 0; i < n; ++i) {
      w[i] = step ? -beta.back() * last[i] : 0;
      for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) w[i] += a.value[k] * v[a.column[k]];
    }
    alpha.push_back(std::inner_product(v.begin(), v.end(), w.begin(), 0.));
    for (int i = 0; i < n; ++i) w[i] -= alpha.back() * v[i];
    beta.push_back(normalize(w));
    if (beta.back() < 1e-12) break;
    last.swap(v);
    v.swap(w);
  }
  // The largest eigenvalue of the tridiagonal matrix (alpha, beta), by bisection.
  double low = 0, high = 0;
  for (std::size_t i = 0; i < alpha.size(); ++i)
    high = std::max(high, alpha[i] + beta[i] + (i ? beta[i - 1] : 0));
  for (int step = 0; step < 40; ++step) {
    const double x = .5 * (low + high);
    bool above = false; // is an eigenvalue above x
    double pivot = -1;
    for (std::size_t i = 0; i < alpha.size() && !above; ++i) {
      pivot = alpha[i] - x - (i ? beta[i - 1] * beta[i - 1] / pivot : 0);
      above = pivot >= 0;
    }
    (above ? low : high) = x;
  }
  return high;
}
// The matrix without its weak couplings, those that are small beside the largest ones of both unknowns, and
// without the couplings of an unknown that has hardly any. Where cells are flat, or in a thin layer, most
// couplings are weak: an interpolation along them would fill the matrices of the coarser levels. Their effect
// on a constant goes to the diagonal. The constant is 1 / scale in the scaled unknowns.
SparseRows strong_part(const SparseRows &a, const std::vector<double> &scale) {
  constexpr double weak = .3, uncoupled = .2;
  const int n = a.rows();
  std::vector<double> largest(n), sum(n);
  for (int i = 0; i < n; ++i)
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k)
      if (a.column[k] != i) {
        largest[i] = std::max(largest[i], std::abs(a.value[k]));
        sum[i] += std::abs(a.value[k]);
      }
  SparseRows strong;
  for (int i = 0; i < n; ++i) {
    const auto at = strong.value.size();
    double dropped = 0;
    std::size_t diagonal = at;
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) {
      const int j = a.column[k];
      if (j == i) diagonal = strong.value.size();
      else if (sum[i] < uncoupled) continue;
      else if (std::abs(a.value[k]) <= weak * std::min(largest[i], largest[j])) {
        dropped += a.value[k] * scale[i] / scale[j];
        continue;
      }
      strong.column.push_back(j);
      strong.value.push_back(a.value[k]);
    }
    strong.value[diagonal] += dropped;
    strong.offset.push_back(mpi_count(strong.column.size()));
  }
  return strong;
}
// Every unknown joins the aggregate of an unknown it is coupled to; -1 for those that are coupled to no other
// one that joins an aggregate, which the smoother solves for by itself. Returns the number of aggregates. They
// follow the order of the rows and have two members at least.
int aggregate(const SparseRows &strong, std::vector<int> &member) {
  constexpr int none = -1, waiting = -2;
  const int n = strong.rows();
  member.assign(n, waiting);
  for (int i = 0; i < n; ++i)
    if (strong.offset[i + 1] - strong.offset[i] <= 1) member[i] = none;
  int count = 0;
  for (int i = 0; i < n; ++i) {
    if (member[i] != waiting) continue;
    bool free = true, alone = true;
    for (int k = strong.offset[i]; k < strong.offset[i + 1]; ++k) {
      const int j = strong.column[k];
      free = free && member[j] < 0;
      alone = alone && (j == i || member[j] == none);
    }
    if (alone) member[i] = none;
    if (alone || !free) continue;
    for (int k = strong.offset[i]; k < strong.offset[i + 1]; ++k)
      if (auto &other = member[strong.column[k]]; other == waiting) other = count;
    ++count;
  }
  // The rest joins the neighbor it is coupled to most.
  auto joined = member;
  for (int i = 0; i < n; ++i) {
    if (member[i] != waiting) continue;
    double strongest = 0;
    for (int k = strong.offset[i]; k < strong.offset[i + 1]; ++k)
      if (member[strong.column[k]] >= 0 && std::abs(strong.value[k]) > strongest) {
        strongest = std::abs(strong.value[k]);
        joined[i] = member[strong.column[k]];
      }
  }
  member.swap(joined);
  return count;
}
} // namespace

std::vector<int> curve_order(const std::vector<V3> &points) {
  V3 lower{}, upper{};
  if (!points.empty()) lower = upper = points.front();
  for (const auto &p : points)
    for (int d = 0; d < 3; ++d) {
      lower[d] = std::min(lower[d], p[d]);
      upper[d] = std::max(upper[d], p[d]);
    }
  const double extent = std::max({upper[0] - lower[0], upper[1] - lower[1], upper[2] - lower[2], 1e-300});
  std::vector<std::pair<std::uint64_t, int>> key(points.size());
  for (std::size_t i = 0; i < points.size(); ++i) {
    std::array<std::uint32_t, 3> x;
    for (int d = 0; d < 3; ++d)
      x[d] = static_cast<std::uint32_t>((points[i][d] - lower[d]) / extent * ((1 << 20) - 1));
    key[i] = {curve_position(x), static_cast<int>(i)};
  }
  std::sort(key.begin(), key.end());
  std::vector<int> order;
  for (const auto &entry : key) order.push_back(entry.second);
  return order;
}
SparseRows transposed(const SparseRows &a, int columns) {
  SparseRows t;
  t.offset.assign(columns + 1, 0);
  for (int j : a.column) ++t.offset[j + 1];
  std::partial_sum(t.offset.begin(), t.offset.end(), t.offset.begin());
  t.column.resize(a.column.size());
  t.value.resize(a.value.size());
  auto next = t.offset;
  for (int i = 0; i < a.rows(); ++i)
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) {
      const int to = next[a.column[k]]++;
      t.column[to] = i;
      t.value[to] = a.value[k];
    }
  return t;
}
SparseRows product(const SparseRows &a, const SparseRows &b, int columns) {
  SparseRows c;
  std::vector<double> sum(columns);
  std::vector<int> seen(columns, -1), row;
  for (int i = 0; i < a.rows(); ++i) {
    row.clear();
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k)
      for (int l = b.offset[a.column[k]]; l < b.offset[a.column[k] + 1]; ++l) {
        const int j = b.column[l];
        if (seen[j] != i) {
          seen[j] = i;
          sum[j] = 0;
          row.push_back(j);
        }
        sum[j] += a.value[k] * b.value[l];
      }
    std::sort(row.begin(), row.end());
    for (int j : row) {
      c.column.push_back(j);
      c.value.push_back(sum[j]);
    }
    c.offset.push_back(mpi_count(c.column.size()));
  }
  return c;
}
GridHierarchy build_hierarchy(SparseRows matrix, int largest) {
  GridHierarchy result;
  auto scale = result.scale = scale_diagonal(matrix);
  while (matrix.rows() > largest) {
    GridLevel level;
    const int n = matrix.rows();
    level.largest_eigenvalue = largest_eigenvalue(matrix);
    std::vector<int> member;
    auto smoother = strong_part(matrix, scale);
    const int count = aggregate(smoother, member);
    // The interpolation that is constant on every aggregate, smoothed by a step of Jacobi.
    SparseRows constant;
    const double weight = 1.4 / level.largest_eigenvalue;
    for (int i = 0; i < n; ++i) {
      if (member[i] >= 0) {
        constant.column.push_back(member[i]);
        constant.value.push_back(1 / scale[i]);
      }
      constant.offset.push_back(mpi_count(constant.column.size()));
      // Not below the sum of the couplings: what is left on the diagonal may be small, or negative.
      double diagonal = 0, sum = 0;
      for (int k = smoother.offset[i]; k < smoother.offset[i + 1]; ++k)
        (smoother.column[k] == i ? diagonal : sum) += std::abs(smoother.value[k]) * scale[i] / scale[smoother.column[k]];
      for (int k = smoother.offset[i]; k < smoother.offset[i + 1]; ++k)
        smoother.value[k] = (smoother.column[k] == i) - weight * smoother.value[k] / std::max(diagonal, sum);
    }
    auto &interpolate = level.prolongation = product(smoother, constant, count);
    auto coarse = product(transposed(interpolate, count), product(matrix, interpolate, count), count);
    scale = scale_diagonal(coarse);
    std::vector<double> size(count);
    for (std::size_t k = 0; k < interpolate.value.size(); ++k) {
      interpolate.value[k] *= scale[interpolate.column[k]];
      size[interpolate.column[k]] += interpolate.value[k] * interpolate.value[k];
    }
    if (count > 0) result.growth *= std::max(1., *std::max_element(size.begin(), size.end()));
    level.matrix = std::move(matrix);
    result.levels.push_back(std::move(level));
    matrix = std::move(coarse);
  }
  result.coarsest = std::move(matrix);
  return result;
}
} // namespace ps
