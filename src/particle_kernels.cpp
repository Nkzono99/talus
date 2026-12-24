#include "talus/particle_kernels.hpp"
#include <cstddef>
// Compiled without fused multiply-add (CMakeLists.txt): the vector operations below
// have to round exactly as the scalar expressions they stand for.
#if defined(__x86_64__) && defined(__GNUC__)
#define TALUS_AVX512
#include <immintrin.h>
// Per function, not per file: inline functions of the headers must stay portable.
#define TALUS_VECTOR __attribute__((target("avx512f,avx512dq,avx512vl")))
#endif

namespace ps {
namespace {
bool vector_allowed = true;
bool cpu_has_vectors() {
#ifdef TALUS_AVX512
  static const bool yes = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
                          __builtin_cpu_supports("avx512vl");
  return yes;
#else
  return false;
#endif
}
} // namespace
bool vector_kernels() { return vector_allowed && cpu_has_vectors(); }
void allow_vector_kernels(bool on) { vector_allowed = on; }
const char *kernel_name() { return vector_kernels() ? "avx512" : "scalar"; }

#ifndef TALUS_AVX512
void trace_flights(Particle *, std::size_t, int, const Mesh &, const Launch *, int *) {
  throw std::logic_error("No vector kernels in this build");
}
void deposit_particles(const std::vector<Particle> &, const Mesh &, const std::vector<double> &,
                       std::vector<FaceLoad> &) {
  throw std::logic_error("No vector kernels in this build");
}
void finish_particles(Particle *, std::size_t, const std::vector<V3> &, const std::vector<Species> &,
                      std::array<double, 2> &) {
  throw std::logic_error("No vector kernels in this build");
}
#else
namespace {
// x, v, weight and remaining of a particle fill one vector register, as do the
// two halves of the geometry at the head of a WalkCell.
static_assert(offsetof(Particle, v) == offsetof(Particle, x) + 24 &&
                  offsetof(Particle, weight) == offsetof(Particle, x) + 48 &&
                  offsetof(Particle, remaining) == offsetof(Particle, x) + 56,
              "The vector kernels read x, v, weight and remaining as one row");
static_assert(offsetof(Particle, species) == offsetof(Particle, cell) + 4 &&
                  offsetof(Particle, crossings) == offsetof(Particle, cell) + 8 &&
                  offsetof(Particle, wall_state) == offsetof(Particle, cell) + 12,
              "The vector kernels read cell, species, crossings and wall_state together");
static_assert(offsetof(Particle, end_kick) == offsetof(Particle, x) + 64, "end_kick follows remaining");
static_assert(offsetof(WalkCell, slope) == 0 && offsetof(WalkCell, x0) == 96 &&
                  offsetof(WalkCell, walk_error_scale) == 120,
              "The vector kernels read slope, x0 and walk_error_scale as two rows");
enum Column { column_x = 0, column_v = 3, column_weight = 6, column_remaining = 7 };

TALUS_VECTOR inline void transpose(__m512d *r) {
  const __m512d a0 = _mm512_unpacklo_pd(r[0], r[1]), a1 = _mm512_unpackhi_pd(r[0], r[1]);
  const __m512d a2 = _mm512_unpacklo_pd(r[2], r[3]), a3 = _mm512_unpackhi_pd(r[2], r[3]);
  const __m512d a4 = _mm512_unpacklo_pd(r[4], r[5]), a5 = _mm512_unpackhi_pd(r[4], r[5]);
  const __m512d a6 = _mm512_unpacklo_pd(r[6], r[7]), a7 = _mm512_unpackhi_pd(r[6], r[7]);
  const __m512d b0 = _mm512_shuffle_f64x2(a0, a2, 0x88), b1 = _mm512_shuffle_f64x2(a4, a6, 0x88);
  const __m512d b2 = _mm512_shuffle_f64x2(a0, a2, 0xdd), b3 = _mm512_shuffle_f64x2(a4, a6, 0xdd);
  const __m512d b4 = _mm512_shuffle_f64x2(a1, a3, 0x88), b5 = _mm512_shuffle_f64x2(a5, a7, 0x88);
  const __m512d b6 = _mm512_shuffle_f64x2(a1, a3, 0xdd), b7 = _mm512_shuffle_f64x2(a5, a7, 0xdd);
  r[0] = _mm512_shuffle_f64x2(b0, b1, 0x88);
  r[4] = _mm512_shuffle_f64x2(b0, b1, 0xdd);
  r[2] = _mm512_shuffle_f64x2(b2, b3, 0x88);
  r[6] = _mm512_shuffle_f64x2(b2, b3, 0xdd);
  r[1] = _mm512_shuffle_f64x2(b4, b5, 0x88);
  r[5] = _mm512_shuffle_f64x2(b4, b5, 0xdd);
  r[3] = _mm512_shuffle_f64x2(b6, b7, 0x88);
  r[7] = _mm512_shuffle_f64x2(b6, b7, 0xdd);
}
// Columns i and i + 1 of eight rows. Pairs broadcast from memory into their place
// leave one shuffle per column, a third of a transposition.
TALUS_VECTOR inline void load_pair(const double *const *r, int i, __m512d &a, __m512d &b) {
  __m512d even = _mm512_castpd128_pd512(_mm_loadu_pd(r[0] + i)), odd = _mm512_castpd128_pd512(_mm_loadu_pd(r[1] + i));
  even = _mm512_mask_broadcast_f64x2(even, 0x0c, _mm_loadu_pd(r[2] + i));
  odd = _mm512_mask_broadcast_f64x2(odd, 0x0c, _mm_loadu_pd(r[3] + i));
  even = _mm512_mask_broadcast_f64x2(even, 0x30, _mm_loadu_pd(r[4] + i));
  odd = _mm512_mask_broadcast_f64x2(odd, 0x30, _mm_loadu_pd(r[5] + i));
  even = _mm512_mask_broadcast_f64x2(even, 0xc0, _mm_loadu_pd(r[6] + i));
  odd = _mm512_mask_broadcast_f64x2(odd, 0xc0, _mm_loadu_pd(r[7] + i));
  a = _mm512_unpacklo_pd(even, odd);
  b = _mm512_unpackhi_pd(even, odd);
}
struct Integers {
  __m256i cell, species, crossings, wall;
};
TALUS_VECTOR inline Integers load_integers(const Particle *const *p) {
  __m256i r[4];
  for (int j = 0; j < 4; ++j)
    r[j] = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_loadu_si128(reinterpret_cast<const __m128i *>(&p[j]->cell))),
        _mm_loadu_si128(reinterpret_cast<const __m128i *>(&p[j + 4]->cell)), 1);
  const __m256i a = _mm256_unpacklo_epi32(r[0], r[1]), b = _mm256_unpackhi_epi32(r[0], r[1]);
  const __m256i c = _mm256_unpacklo_epi32(r[2], r[3]), d = _mm256_unpackhi_epi32(r[2], r[3]);
  return {_mm256_unpacklo_epi64(a, c), _mm256_unpackhi_epi64(a, c), _mm256_unpacklo_epi64(b, d),
          _mm256_unpackhi_epi64(b, d)};
}
// slope[component][face] for the four faces, then x0 and walk_error_scale.
struct CellRows {
  __m512d slope[3][4], x0[3], scale;
};
TALUS_VECTOR inline void load_cells(const WalkCell *cells, const int *cell, CellRows &out) {
  __m512d g[16];
  const __m256i index = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(cell));
  if (_mm256_cmpneq_epi32_mask(index, _mm256_set1_epi32(cell[0])) == 0) {
    const double *c = cells[cell[0]].slope[0].data();
    for (int i = 0; i < 16; ++i) g[i] = _mm512_set1_pd(c[i]);
  } else {
    const double *r[8];
    for (int j = 0; j < 8; ++j) r[j] = cells[cell[j]].slope[0].data();
    for (int i = 0; i < 16; i += 2) load_pair(r, i, g[i], g[i + 1]);
  }
  for (int d = 0; d < 3; ++d)
    for (int i = 0; i < 4; ++i) out.slope[d][i] = g[4 * d + i];
  for (int d = 0; d < 3; ++d) out.x0[d] = g[12 + d];
  out.scale = g[15];
}
TALUS_VECTOR inline __m512d slope_dot(const CellRows &c, int face, const __m512d *p) {
  return _mm512_add_pd(_mm512_add_pd(_mm512_mul_pd(c.slope[0][face], p[0]),
                                     _mm512_mul_pd(c.slope[1][face], p[1])),
                       _mm512_mul_pd(c.slope[2][face], p[2]));
}
TALUS_VECTOR inline void barycentric(const CellRows &c, const __m512d *x, __m512d *l) {
  const __m512d d[3] = {_mm512_sub_pd(x[0], c.x0[0]), _mm512_sub_pd(x[1], c.x0[1]),
                        _mm512_sub_pd(x[2], c.x0[2])};
  for (int i = 1; i < 4; ++i) l[i] = slope_dot(c, i, d);
  l[0] = _mm512_sub_pd(_mm512_sub_pd(_mm512_sub_pd(_mm512_set1_pd(1), l[1]), l[2]), l[3]);
}
// Flights by component. Eight spare entries let the last group of a list be read
// and written as a whole.
struct alignas(64) FlightList {
  double x[3][flight_block + 8], v[3][flight_block + 8], remaining[flight_block + 8];
  int cell[flight_block + 8], crossings[flight_block + 8], index[flight_block + 8];
};
constexpr int nothing_to_do = -3; // in terminal, until the block is written back
struct FlightRow {
  __m512d x[3], v[3], remaining;
  __m256i cell, crossings, index;
};
struct Step {
  __mmask8 stays, crosses; // the rest of the live flights is for the scalar walk
  __m512d endpoint[3];     // of those that stay in the cell
  FlightRow next;          // those that pass into the next one
};
inline __m256i *lanes(int *p) { return reinterpret_cast<__m256i *>(p); }
inline void prefetch(const WalkCell &c) {
  _mm_prefetch(reinterpret_cast<const char *>(&c), _MM_HINT_T0);
  _mm_prefetch(reinterpret_cast<const char *>(&c) + 64, _MM_HINT_T0);
}
// One pass of the loop in trace_to_event for up to eight flights.
TALUS_VECTOR __attribute__((always_inline)) inline void step(const WalkCell *cells, const int *cell,
                                                             double extent, const FlightRow &f, __mmask8 live,
                                                             Step &out) {
  const __m512d zero = _mm512_setzero_pd(), one = _mm512_set1_pd(1);
  CellRows c;
  load_cells(cells, cell, c);
  __m512d a[4], b[4], path = zero;
  for (int d = 0; d < 3; ++d) {
    const __m512d advance = _mm512_mul_pd(f.remaining, f.v[d]);
    out.endpoint[d] = _mm512_add_pd(f.x[d], advance);
    path = _mm512_max_pd(path, _mm512_abs_pd(advance));
  }
  barycentric(c, f.x, a);
  for (int i = 0; i < 4; ++i) b[i] = _mm512_add_pd(a[i], _mm512_mul_pd(f.remaining, slope_dot(c, i, f.v)));
  // At least the bound of the scalar walk: no coordinate exceeds extent + path.
  const __m512d bound = _mm512_mul_pd(c.scale, _mm512_add_pd(_mm512_set1_pd(1 + extent), path));
  const __m512d band = _mm512_max_pd(bound, _mm512_set1_pd(1e-12));
  // Every comparison is false for NaN, which leaves the flight to the checks of
  // the scalar walk. So does a face within the band, whose tolerance matters.
  __mmask8 clear = _mm512_mask_cmp_pd_mask(live, c.scale, zero, _CMP_GT_OQ);
  clear = _mm512_mask_cmp_pd_mask(clear, bound, _mm512_set1_pd(.01), _CMP_LT_OQ);
  clear = _mm512_mask_cmp_pd_mask(clear, _mm512_min_pd(_mm512_min_pd(a[0], a[1]), _mm512_min_pd(a[2], a[3])),
                                  _mm512_set1_pd(-1e-8), _CMP_GE_OQ);
  __mmask8 hit[4];
  for (int i = 0; i < 4; ++i) {
    hit[i] = _mm512_cmp_pd_mask(b[i], zero, _CMP_LT_OQ);
    clear = _mm512_mask_cmp_pd_mask(clear, _mm512_abs_pd(b[i]), band, _CMP_GT_OQ);
  }
  clear = _mm256_mask_cmplt_epi32_mask(clear, f.crossings, _mm256_set1_epi32(100000));
  // Beyond the band a negative b is a hit with a - b > 0. The nearest face has the
  // least max(a, 0) / (a - b); compare products and divide once. The order of the
  // rounded quotients is certain unless the products agree to 1e-13.
  __m512d numerator = one, fall = _mm512_set1_pd(.25); // farther than any hit
  __m256i face = _mm256_setzero_si256();
  __mmask8 leaves = 0, tie = 0;
  for (int i = 0; i < 4; ++i) {
    const __mmask8 h = hit[i] & clear;
    const __m512d above = _mm512_max_pd(a[i], zero), drop = _mm512_sub_pd(a[i], b[i]);
    const __m512d mine = _mm512_mul_pd(above, fall), best = _mm512_mul_pd(numerator, drop);
    const __mmask8 nearer = _mm512_mask_cmp_pd_mask(h, mine, best, _CMP_LT_OQ);
    tie |= _mm512_mask_cmp_pd_mask(h, _mm512_abs_pd(_mm512_sub_pd(mine, best)),
                                   _mm512_mul_pd(best, _mm512_set1_pd(1e-13)), _CMP_LE_OQ);
    numerator = _mm512_mask_mov_pd(numerator, nearer, above);
    fall = _mm512_mask_mov_pd(fall, nearer, drop);
    face = _mm256_mask_set1_epi32(face, nearer, i);
    leaves |= h;
  }
  out.stays = clear & ~leaves;
  out.crosses = leaves & ~tie;
  if (!out.crosses) return;
  const __m512d fraction = _mm512_div_pd(numerator, fall);
  // Byte offsets of link[face] in the cell array.
  const __m512i entry = _mm512_add_epi64(
      _mm512_mullo_epi64(_mm512_cvtepi32_epi64(f.cell), _mm512_set1_epi64(sizeof(WalkCell))),
      _mm512_add_epi64(_mm512_slli_epi64(_mm512_cvtepi32_epi64(face), 2),
                       _mm512_set1_epi64(offsetof(WalkCell, link))));
  out.next.cell = _mm512_mask_i64gather_epi32(_mm256_set1_epi32(-1), out.crosses, entry, cells, 1);
  const __m512d part = _mm512_mul_pd(_mm512_min_pd(fraction, one), f.remaining);
  out.next.remaining = _mm512_mul_pd(f.remaining, _mm512_max_pd(_mm512_sub_pd(one, fraction), zero));
  for (int d = 0; d < 3; ++d) {
    out.next.x[d] = _mm512_add_pd(f.x[d], _mm512_mul_pd(part, f.v[d]));
    out.next.v[d] = f.v[d];
  }
  out.next.crossings = _mm256_add_epi32(f.crossings, _mm256_set1_epi32(1));
  out.next.index = f.index;
  out.crosses = _mm256_mask_cmpge_epi32_mask(out.crosses, out.next.cell, _mm256_setzero_si256());
  out.crosses = _mm512_mask_cmp_pd_mask(out.crosses, out.next.remaining, zero, _CMP_GT_OQ);
}
TALUS_VECTOR __attribute__((always_inline)) inline int append(FlightList &list, int at, const FlightRow &f,
                                                              __mmask8 keep) {
  for (int d = 0; d < 3; ++d) {
    _mm512_storeu_pd(list.x[d] + at, _mm512_maskz_compress_pd(keep, f.x[d]));
    _mm512_storeu_pd(list.v[d] + at, _mm512_maskz_compress_pd(keep, f.v[d]));
  }
  _mm512_storeu_pd(list.remaining + at, _mm512_maskz_compress_pd(keep, f.remaining));
  _mm256_storeu_si256(lanes(list.cell + at), _mm256_maskz_compress_epi32(keep, f.cell));
  _mm256_storeu_si256(lanes(list.crossings + at), _mm256_maskz_compress_epi32(keep, f.crossings));
  _mm256_storeu_si256(lanes(list.index + at), _mm256_maskz_compress_epi32(keep, f.index));
  return at + __builtin_popcount(keep);
}
TALUS_VECTOR inline __mmask8 first_lanes(int n) { return n >= 8 ? 0xff : static_cast<__mmask8>((1u << n) - 1); }
// 0 <= index < size for all eight.
TALUS_VECTOR inline bool within(__m256i index, std::size_t size) {
  return _mm256_cmplt_epu32_mask(index, _mm256_set1_epi32(static_cast<int>(size))) == 0xff;
}
TALUS_VECTOR inline __m512d by_species(__m256i species, const double *table) {
  return _mm512_permutexvar_pd(_mm512_cvtepi32_epi64(species), _mm512_loadu_pd(table));
}
// Three components of eight vectors, by component.
TALUS_VECTOR inline void load_vectors(const std::vector<V3> &from, const int *cell, __m512d *out) {
  __m512d z[4];
  for (int j = 0; j < 4; ++j)
    z[j] = _mm512_insertf64x4(_mm512_castpd256_pd512(_mm256_maskz_loadu_pd(7, from[cell[j]].data())),
                              _mm256_maskz_loadu_pd(7, from[cell[j + 4]].data()), 1);
  const __m512d a0 = _mm512_unpacklo_pd(z[0], z[1]), a1 = _mm512_unpackhi_pd(z[0], z[1]);
  const __m512d a2 = _mm512_unpacklo_pd(z[2], z[3]), a3 = _mm512_unpackhi_pd(z[2], z[3]);
  const __m512i even = _mm512_setr_epi64(0, 1, 8, 9, 4, 5, 12, 13);
  out[0] = _mm512_permutex2var_pd(a0, even, a2);
  out[1] = _mm512_permutex2var_pd(a1, even, a3);
  out[2] = _mm512_permutex2var_pd(a0, _mm512_setr_epi64(2, 3, 10, 11, 6, 7, 14, 15), a2);
}
// Four components of eight vectors, by vector.
TALUS_VECTOR inline void split_vectors(const __m512d *q, __m256d *out) {
  const __m512d t0 = _mm512_unpacklo_pd(q[0], q[1]), t1 = _mm512_unpackhi_pd(q[0], q[1]);
  const __m512d t2 = _mm512_unpacklo_pd(q[2], q[3]), t3 = _mm512_unpackhi_pd(q[2], q[3]);
  const __m512i low = _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11);
  const __m512i high = _mm512_setr_epi64(4, 5, 12, 13, 6, 7, 14, 15);
  const __m512d r[4] = {_mm512_permutex2var_pd(t0, low, t2), _mm512_permutex2var_pd(t1, low, t3),
                        _mm512_permutex2var_pd(t0, high, t2), _mm512_permutex2var_pd(t1, high, t3)};
  for (int k = 0; k < 2; ++k)
    for (int j = 0; j < 2; ++j) {
      out[4 * k + j] = _mm512_castpd512_pd256(r[2 * k + j]);
      out[4 * k + 2 + j] = _mm512_extractf64x4_pd(r[2 * k + j], 1);
    }
}
std::array<double, 8> species_table(const std::vector<double> &value) {
  require(value.size() <= 8, "The vector kernels hold at most eight species");
  std::array<double, 8> table{};
  std::copy(value.begin(), value.end(), table.begin());
  return table;
}
} // namespace

TALUS_VECTOR void trace_flights(Particle *first, std::size_t stride, int count, const Mesh &mesh,
                                const Launch *launch, int *terminal) {
  const auto at = [first, stride](int i) -> Particle & {
    return *reinterpret_cast<Particle *>(reinterpret_cast<char *>(first) + stride * i);
  };
  const auto *cells = mesh.walk_cells.data();
  const auto owned = static_cast<int>(mesh.cells.size());
  double extent = 0;
  for (int d = 0; d < 3; ++d) extent = std::max({extent, std::abs(mesh.lower[d]), std::abs(mesh.upper[d])});
  extent *= 1 + 1e-6; // a particle may lie outside its cell by the walk tolerance
  // The state each flight of the block ends in, or is left in for trace_to_event;
  // then the flights on their way, closed up after every step.
  FlightList end, list;
  int n = 0;
  for (int i = 0; i < count; ++i) prefetch(cells[at(i).cell >= 0 && at(i).cell < owned ? at(i).cell : 0]);
  for (int k = 0; k < count; k += 8) {
    const Particle *p[8];
    const double *r[8];
    for (int j = 0; j < 8; ++j) {
      p[j] = &at(std::min(k + j, count - 1));
      r[j] = p[j]->x.data();
    }
    const __mmask8 used = first_lanes(count - k);
    const auto integers = load_integers(p);
    __mmask8 live = _mm256_mask_cmplt_epu32_mask(used, integers.cell, _mm256_set1_epi32(owned));
    __mmask8 idle = 0;
    alignas(32) int cell[8];
    FlightRow f;
    load_pair(r, column_x, f.x[0], f.x[1]);
    load_pair(r, column_x + 2, f.x[2], f.v[0]);
    load_pair(r, column_v + 1, f.v[1], f.v[2]);
    f.index = _mm256_add_epi32(_mm256_set1_epi32(k), _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7));
    f.cell = integers.cell;
    if (launch) {
      require(live == used, "Invalid particle walk cell");
      require(within(integers.species, launch->species), "Invalid particle species");
      _mm256_store_si256(lanes(cell), f.cell);
      __m512d e[3];
      load_vectors(*launch->electric, cell, e);
      const __m512d factor = by_species(integers.species, launch->factor.data());
      for (int d = 0; d < 3; ++d) f.v[d] = _mm512_add_pd(f.v[d], _mm512_mul_pd(factor, e[d]));
      f.remaining = _mm512_set1_pd(launch->dt);
      f.crossings = _mm256_setzero_si256();
    } else {
      __m512d weight;
      load_pair(r, column_weight, weight, f.remaining);
      f.crossings = integers.crossings;
      idle = _mm512_mask_cmp_pd_mask(used, f.remaining, _mm512_setzero_pd(), _CMP_NGT_UQ);
      live = _mm256_mask_cmplt_epi32_mask(live & ~idle, integers.wall, _mm256_setzero_si256());
      // Any owned cell serves the lanes that take no part.
      _mm256_store_si256(lanes(cell), _mm256_maskz_mov_epi32(live, f.cell));
    }
    Step s;
    s.stays = s.crosses = 0;
    for (int d = 0; d < 3; ++d) s.endpoint[d] = f.x[d];
    if (live) step(cells, cell, extent, f, live, s);
    for (int d = 0; d < 3; ++d) {
      _mm512_store_pd(end.x[d] + k, _mm512_mask_mov_pd(f.x[d], s.stays, s.endpoint[d]));
      _mm512_store_pd(end.v[d] + k, f.v[d]);
    }
    _mm512_store_pd(end.remaining + k, _mm512_mask_mov_pd(f.remaining, s.stays, _mm512_setzero_pd()));
    _mm256_store_si256(lanes(end.cell + k), f.cell);
    _mm256_store_si256(lanes(end.crossings + k),
                       _mm256_mask_add_epi32(f.crossings, s.stays, f.crossings, _mm256_set1_epi32(1)));
    for (int j = 0; j < std::min(8, count - k); ++j)
      terminal[k + j] = s.stays >> j & 1 ? -1 : idle >> j & 1 ? nothing_to_do : flight_unfinished;
    if (s.crosses) n = append(list, n, s.next, s.crosses);
  }
  while (n > 0) {
    // The unused lanes of the last group repeat its first cell.
    for (int j = n; j & 7; ++j) list.cell[j] = list.cell[n & ~7];
    for (int j = 0; j < n; ++j) prefetch(cells[list.cell[j]]);
    int next = 0;
    for (int k = 0; k < n; k += 8) {
      const __mmask8 live = first_lanes(n - k);
      FlightRow f;
      for (int d = 0; d < 3; ++d) {
        f.x[d] = _mm512_load_pd(list.x[d] + k);
        f.v[d] = _mm512_load_pd(list.v[d] + k);
      }
      f.remaining = _mm512_load_pd(list.remaining + k);
      f.cell = _mm256_load_si256(lanes(list.cell + k));
      f.crossings = _mm256_load_si256(lanes(list.crossings + k));
      f.index = _mm256_load_si256(lanes(list.index + k));
      Step s;
      step(cells, list.cell + k, extent, f, live, s);
      // The velocity does not change on the way. Read the list before append
      // reuses its place.
      if (s.stays) {
        alignas(64) double x[3][8];
        for (int d = 0; d < 3; ++d) _mm512_store_pd(x[d], s.endpoint[d]);
        for (__mmask8 m = s.stays; m; m &= m - 1) {
          const int j = __builtin_ctz(m), i = list.index[k + j];
          for (int d = 0; d < 3; ++d) end.x[d][i] = x[d][j];
          end.remaining[i] = 0;
          end.cell[i] = list.cell[k + j];
          end.crossings[i] = list.crossings[k + j] + 1;
          terminal[i] = -1;
        }
      }
      for (__mmask8 m = live & ~(s.stays | s.crosses); m; m &= m - 1) {
        const int j = k + __builtin_ctz(m), i = list.index[j];
        for (int d = 0; d < 3; ++d) end.x[d][i] = list.x[d][j];
        end.remaining[i] = list.remaining[j];
        end.cell[i] = list.cell[j];
        end.crossings[i] = list.crossings[j];
      }
      if (s.crosses) next = append(list, next, s.next, s.crosses);
    }
    n = next;
  }
  for (int k = 0; k < count; k += 8) {
    __m512d r[8];
    for (int d = 0; d < 3; ++d) {
      r[column_x + d] = _mm512_load_pd(end.x[d] + k);
      r[column_v + d] = _mm512_load_pd(end.v[d] + k);
    }
    r[column_weight] = _mm512_setzero_pd(); // not written
    r[column_remaining] = _mm512_load_pd(end.remaining + k);
    transpose(r);
    for (int i = k; i < std::min(k + 8, count); ++i) {
      if (terminal[i] == nothing_to_do) {
        terminal[i] = -1;
        continue;
      }
      auto &p = at(i);
      _mm512_mask_storeu_pd(p.x.data(), 0xff & ~(1 << column_weight), r[i - k]);
      p.crossings = end.crossings[i];
      if (launch) {
        p.end_kick = .5 * launch->dt;
        p.wall_state = -1;
      }
      p.cell = end.cell[i];
      if (terminal[i] == -1 && p.cell >= owned) {
        const auto home = mesh.halo_home[p.cell - owned];
        p.cell = home.cell;
        terminal[i] = 4 + home.rank;
      }
    }
  }
}

TALUS_VECTOR void deposit_particles(const std::vector<Particle> &particles, const Mesh &mesh,
                                    const std::vector<double> &charge, std::vector<FaceLoad> &load) {
  const auto table = species_table(charge);
  const auto *cells = mesh.walk_cells.data();
  const auto total = particles.size();
  alignas(32) int cell[8];
  for (std::size_t k = 0; k < total; k += 8) {
    const Particle *p[8];
    const double *r[8];
    const int n = static_cast<int>(std::min<std::size_t>(8, total - k));
    for (int j = 0; j < 8; ++j) {
      p[j] = particles.data() + k + std::min(j, n - 1);
      r[j] = p[j]->x.data();
    }
    const auto integers = load_integers(p);
    require(within(integers.cell, mesh.cells.size()), "Invalid deposition cell");
    require(within(integers.species, charge.size()), "Invalid particle species");
    _mm256_store_si256(lanes(cell), integers.cell);
    __m512d x[3], w[4], unused, weight;
    load_pair(r, column_x, x[0], x[1]);
    load_pair(r, column_x + 2, x[2], unused);
    load_pair(r, column_weight, weight, unused);
    CellRows c;
    load_cells(cells, cell, c);
    barycentric(c, x, w);
    __mmask8 inside = 0xff;
    for (int i = 0; i < 4; ++i) inside = _mm512_mask_cmp_pd_mask(inside, w[i], _mm512_set1_pd(-1e-9), _CMP_GE_OQ);
    for (int j = 0; j < n && inside != 0xff; ++j) {
      const auto l = cells[cell[j]].barycentric(p[j]->x);
      if (!(std::min({l[0], l[1], l[2], l[3]}) >= -1e-9))
        require(*std::min_element(l.begin(), l.end()) >= -cells[cell[j]].barycentric_tolerance(p[j]->x, 1e-9),
                "Particle outside its owning cell during deposition");
    }
    const __m512d q = _mm512_mul_pd(weight, by_species(integers.species, table.data()));
    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, w[i]);
    __m256d share[8];
    split_vectors(w, share);
    // One after the other in storage order: neighbors mostly share a cell.
    __m256d sum = _mm256_loadu_pd(load[cell[0]].data());
    for (int j = 0;;) {
      sum = _mm256_add_pd(sum, share[j]);
      const int from = cell[j];
      if (++j < n && cell[j] == from) continue;
      _mm256_storeu_pd(load[from].data(), sum);
      if (j >= n) break;
      sum = _mm256_loadu_pd(load[cell[j]].data());
    }
  }
}

TALUS_VECTOR void finish_particles(Particle *first, std::size_t count, const std::vector<V3> &electric,
                                   const std::vector<Species> &species, std::array<double, 2> &sum) {
  std::vector<double> values[3];
  for (const auto &s : species) {
    values[0].push_back(s.charge / s.mass);
    values[1].push_back(s.charge);
    values[2].push_back(.5 * s.mass);
  }
  const std::array<double, 8> ratio = species_table(values[0]), charge = species_table(values[1]),
                              half_mass = species_table(values[2]);
  const __m512d zero = _mm512_setzero_pd();
  alignas(32) int cell[8];
  for (std::size_t k = 0; k < count; k += 8) {
    const Particle *p[8];
    const double *r[8];
    const int n = static_cast<int>(std::min<std::size_t>(8, count - k));
    for (int j = 0; j < 8; ++j) {
      p[j] = first + k + std::min(j, n - 1);
      r[j] = p[j]->x.data();
    }
    const auto integers = load_integers(p);
    require(within(integers.cell, electric.size()) && within(integers.species, species.size()),
            "Invalid particle cell or species");
    _mm256_store_si256(lanes(cell), integers.cell);
    __m512d e[3], v[4], weight, remaining, end_kick, unused;
    load_pair(r, column_x + 2, unused, v[0]);
    load_pair(r, column_v + 1, v[1], v[2]);
    load_pair(r, column_weight, weight, remaining);
    load_pair(r, column_remaining, unused, end_kick);
    require(_mm512_cmp_pd_mask(remaining, zero, _CMP_EQ_OQ) == 0xff, "Cannot finish a particle still in flight");
    load_vectors(electric, cell, e);
    const __m512d scale = _mm512_mul_pd(by_species(integers.species, ratio.data()), end_kick);
    for (int d = 0; d < 3; ++d) v[d] = _mm512_add_pd(v[d], _mm512_mul_pd(scale, e[d]));
    v[3] = zero; // end_kick
    const __m512d square = _mm512_add_pd(
        _mm512_add_pd(_mm512_mul_pd(v[0], v[0]), _mm512_mul_pd(v[1], v[1])), _mm512_mul_pd(v[2], v[2]));
    require(_mm512_cmp_pd_mask(square, _mm512_set1_pd(std::numeric_limits<double>::infinity()), _CMP_LT_OQ) == 0xff,
            "Nonfinite particle velocity");
    alignas(64) double carried[8], kinetic[8];
    _mm512_store_pd(carried, _mm512_mul_pd(weight, by_species(integers.species, charge.data())));
    _mm512_store_pd(kinetic, _mm512_mul_pd(_mm512_mul_pd(by_species(integers.species, half_mass.data()), weight), square));
    __m256d out[8];
    split_vectors(v, out);
    for (int j = 0; j < n; ++j) {
      auto &to = first[k + j];
      _mm256_mask_storeu_pd(to.v.data(), 7, out[j]);
      to.end_kick = 0;
      to.wall_state = -1;
      sum[0] += carried[j];
      sum[1] += kinetic[j];
    }
  }
}
#endif
} // namespace ps
