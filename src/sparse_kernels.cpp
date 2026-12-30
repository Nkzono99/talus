#include "talus/sparse_kernels.hpp"
#include "talus/particle_kernels.hpp"
#include <algorithm>
// Compiled without fused multiply-add (CMakeLists.txt), like the particle kernels: the vector
// code adds in the order of the scalar code.
#if defined(__x86_64__) && defined(__GNUC__)
#define TALUS_AVX512
#include <immintrin.h>
#define TALUS_VECTOR __attribute__((target("avx512f,avx512dq,avx512vl")))
#endif

namespace ps {
template <class T> SlicedRows<T>::SlicedRows(const SparseRows &a) {
  constexpr int long_row = 256;
  const auto length = [&](int i) { return a.offset[i + 1] - a.offset[i]; };
  for (int first = 0; first < a.rows(); first += lanes) {
    const int end = std::min(a.rows(), first + lanes);
    int width = 0;
    for (int i = first; i < end; ++i)
      if (length(i) <= long_row) width = std::max(width, length(i));
    const auto at = value.size();
    value.resize(at + static_cast<std::size_t>(width) * lanes, 0);
    column.resize(value.size(), 0);
    for (int i = first; i < end; ++i) {
      const auto *j = a.column.data() + a.offset[i];
      const auto *v = a.value.data() + a.offset[i];
      if (length(i) > long_row)
        long_rows.push_back({i, {j, j + length(i)}, {v, v + length(i)}});
      else
        for (int k = 0; k < width && length(i) > 0; ++k) {
          const auto to = at + static_cast<std::size_t>(k) * lanes + (i - first);
          column[to] = j[std::min(k, length(i) - 1)];
          if (k < length(i)) value[to] = static_cast<T>(v[k]);
        }
    }
    begin.push_back(mpi_count(value.size()));
  }
}
template struct SlicedRows<float>;
template struct SlicedRows<double>;

namespace {
template <bool subtract, class T> void scalar_product(const SlicedRows<T> &a, const T *x, T *y) {
  constexpr int lanes = SlicedRows<T>::lanes;
  for (std::size_t s = 0; s + 1 < a.begin.size(); ++s) {
    std::array<T, lanes> sum{};
    for (int k = a.begin[s]; k < a.begin[s + 1]; k += lanes)
      for (int i = 0; i < lanes; ++i) sum[i] += a.value[k + i] * x[a.column[k + i]];
    for (int i = 0; i < lanes; ++i) y[s * lanes + i] = subtract ? y[s * lanes + i] - sum[i] : sum[i];
  }
}
// The 32 partial sums of a row of a dense product.
float add_up(const float *part) {
  float sum[16];
  for (int i = 0; i < 16; ++i) sum[i] = part[i] + part[16 + i];
  for (int n = 8; n > 0; n /= 2)
    for (int i = 0; i < n; ++i) sum[i] += sum[n + i];
  return sum[0];
}
double add_up(const double *part) {
  return ((part[0] + part[1]) + (part[2] + part[3])) + ((part[4] + part[5]) + (part[6] + part[7]));
}
#ifdef TALUS_AVX512
template <bool subtract> TALUS_VECTOR void vector_product(const SlicedRows<float> &a, const float *x, float *y) {
  for (std::size_t s = 0; s + 1 < a.begin.size(); ++s) {
    __m512 sum = _mm512_setzero_ps();
    for (int k = a.begin[s]; k < a.begin[s + 1]; k += 16) {
      const __m512 from = _mm512_i32gather_ps(_mm512_load_si512(&a.column[k]), x, 4);
      sum = _mm512_add_ps(sum, _mm512_mul_ps(_mm512_load_ps(&a.value[k]), from));
    }
    if (subtract) sum = _mm512_sub_ps(_mm512_loadu_ps(y + 16 * s), sum);
    _mm512_storeu_ps(y + 16 * s, sum);
  }
}
template <bool subtract> TALUS_VECTOR void vector_product(const SlicedRows<double> &a, const double *x, double *y) {
  for (std::size_t s = 0; s + 1 < a.begin.size(); ++s) {
    __m512d sum = _mm512_setzero_pd();
    for (int k = a.begin[s]; k < a.begin[s + 1]; k += 8) {
      const __m256i column = _mm256_load_si256(reinterpret_cast<const __m256i *>(&a.column[k]));
      sum = _mm512_add_pd(sum, _mm512_mul_pd(_mm512_load_pd(&a.value[k]), _mm512_i32gather_pd(column, x, 8)));
    }
    if (subtract) sum = _mm512_sub_pd(_mm512_loadu_pd(y + 8 * s), sum);
    _mm512_storeu_pd(y + 8 * s, sum);
  }
}
TALUS_VECTOR void vector_product(const DenseRows<float> &a, const float *x, float *y) {
  constexpr int block = 4; // rows at a time
  alignas(64) float part[block][32];
  for (int row = 0; row < a.rows; row += block) {
    const int count = std::min(block, a.rows - row);
    const float *entry[block];
    __m512 sum[block][2];
    for (int i = 0; i < block; ++i) {
      entry[i] = a.value.data() + static_cast<std::size_t>(row + std::min(i, count - 1)) * a.stride;
      sum[i][0] = sum[i][1] = _mm512_setzero_ps();
    }
    for (int j = 0; j < a.stride; j += 16) {
      const __m512 from = _mm512_load_ps(x + j);
      const int half = j / 16 % 2;
      for (int i = 0; i < block; ++i)
        sum[i][half] = _mm512_add_ps(sum[i][half], _mm512_mul_ps(_mm512_load_ps(entry[i] + j), from));
    }
    for (int i = 0; i < count; ++i) {
      _mm512_store_ps(part[i], sum[i][0]);
      _mm512_store_ps(part[i] + 16, sum[i][1]);
      y[row + i] = add_up(part[i]);
    }
  }
}
TALUS_VECTOR double vector_dot(const double *a, const double *b, int count) {
  __m512d sum = _mm512_setzero_pd();
  for (int i = 0; i < count; i += 8)
    sum = _mm512_add_pd(sum, _mm512_mul_pd(_mm512_loadu_pd(a + i), _mm512_loadu_pd(b + i)));
  alignas(64) double part[8];
  _mm512_store_pd(part, sum);
  return add_up(part);
}
TALUS_VECTOR void vector_subtract(double factor, const double *x, double *y, int count) {
  const __m512d f = _mm512_set1_pd(factor);
  for (int i = 0; i < count; i += 8)
    _mm512_storeu_pd(y + i, _mm512_sub_pd(_mm512_loadu_pd(y + i), _mm512_mul_pd(f, _mm512_loadu_pd(x + i))));
}
TALUS_VECTOR void vector_subtract(const double *factors, const double *x, std::size_t stride, int rows, double *y, int count) {
  int j = 0;
  for (; j + 64 <= count; j += 64) {
    __m512d value[8];
    for (int i = 0; i < 8; ++i) value[i] = _mm512_loadu_pd(y + j + 8 * i);
    for (int k = 0; k < rows; ++k) {
      const __m512d f = _mm512_set1_pd(factors[k]);
      const double *row = x + k * stride + j;
      for (int i = 0; i < 8; ++i) value[i] = _mm512_sub_pd(value[i], _mm512_mul_pd(f, _mm512_loadu_pd(row + 8 * i)));
    }
    for (int i = 0; i < 8; ++i) _mm512_storeu_pd(y + j + 8 * i, value[i]);
  }
  for (; j < count; j += 8) {
    const auto here = static_cast<__mmask8>(count - j >= 8 ? 0xff : (1 << (count - j)) - 1);
    __m512d value = _mm512_maskz_loadu_pd(here, y + j);
    for (int k = 0; k < rows; ++k)
      value = _mm512_sub_pd(value, _mm512_mul_pd(_mm512_set1_pd(factors[k]), _mm512_maskz_loadu_pd(here, x + k * stride + j)));
    _mm512_mask_storeu_pd(y + j, here, value);
  }
}
#endif
template <bool subtract, class T> void product(const SlicedRows<T> &a, const T *x, T *y) {
#ifdef TALUS_AVX512
  if (vector_kernels()) vector_product<subtract>(a, x, y);
  else
#endif
    scalar_product<subtract>(a, x, y);
  for (const auto &row : a.long_rows) { // their lanes in the slices hold zeros
    T sum = 0;
    for (std::size_t k = 0; k < row.column.size(); ++k) sum += row.value[k] * x[row.column[k]];
    y[row.row] = subtract ? y[row.row] - sum : sum;
  }
}
} // namespace
template <class T> void multiply(const SlicedRows<T> &a, const T *x, T *y) { product<false>(a, x, y); }
template <class T> void subtract_product(const SlicedRows<T> &a, const T *x, T *y) { product<true>(a, x, y); }
template void multiply(const SlicedRows<float> &, const float *, float *);
template void multiply(const SlicedRows<double> &, const double *, double *);
template void subtract_product(const SlicedRows<float> &, const float *, float *);
template void subtract_product(const SlicedRows<double> &, const double *, double *);
void multiply(const DenseRows<float> &a, const float *x, float *y) {
#ifdef TALUS_AVX512
  if (vector_kernels()) return vector_product(a, x, y);
#endif
  for (int row = 0; row < a.rows; ++row) {
    const float *entry = a.value.data() + static_cast<std::size_t>(row) * a.stride;
    float part[32] = {};
    for (int j = 0; j < a.stride; ++j) part[j % 32] += entry[j] * x[j];
    y[row] = add_up(part);
  }
}
void multiply(const DenseRows<double> &a, const double *x, double *y) {
  for (int row = 0; row < a.rows; ++row)
    y[row] = dot_product(a.value.data() + static_cast<std::size_t>(row) * a.stride, x, a.stride);
}
double dot_product(const double *a, const double *b, int count) {
#ifdef TALUS_AVX512
  if (vector_kernels()) return vector_dot(a, b, count);
#endif
  double part[8] = {};
  for (int i = 0; i < count; i += 8)
    for (int k = 0; k < 8; ++k) part[k] += a[i + k] * b[i + k];
  return add_up(part);
}
void subtract_multiple(double factor, const double *x, double *y, int count) {
#ifdef TALUS_AVX512
  if (vector_kernels()) return vector_subtract(factor, x, y, count);
#endif
  for (int i = 0; i < count; ++i) y[i] -= factor * x[i];
}
void subtract_multiples(const double *factors, const double *x, std::size_t stride, int rows, double *y, int count) {
#ifdef TALUS_AVX512
  if (vector_kernels()) return vector_subtract(factors, x, stride, rows, y, count);
#endif
  int k = 0;
  for (; k + 4 <= rows; k += 4) {
    const double *a = x + k * stride, *b = a + stride, *c = b + stride, *d = c + stride;
    const double fa = factors[k], fb = factors[k + 1], fc = factors[k + 2], fd = factors[k + 3];
    for (int j = 0; j < count; ++j) y[j] = y[j] - fa * a[j] - fb * b[j] - fc * c[j] - fd * d[j];
  }
  for (; k < rows; ++k)
    for (int j = 0; j < count; ++j) y[j] -= factors[k] * x[k * stride + j];
}
} // namespace ps
