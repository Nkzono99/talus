#include "talus/particle_kernels.hpp"
#include <algorithm>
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
// The kicks of push_particles; the way through the mesh is left to trace_to_event.
void push_scalar(const Push &push, std::size_t first, int count, PushedBlock &out, std::array<double, 2> &sum) {
  const auto &p = push.particles;
  for (int i = 0; i < count; ++i) {
    const auto tag = p.tag[first + i];
    const int cell = p.cell_of(tag), si = p.species_of(tag);
    require(static_cast<std::size_t>(cell) < push.mesh.cells.size(), "Invalid particle walk cell");
    require(static_cast<std::size_t>(si) < push.physics.species.size(), "Invalid particle species");
    const auto &species = push.physics.species[si];
    const double charge_mass = species.charge / species.mass, weight = p.weight[first + i];
    const auto electric = push.electric ? (*push.electric)[cell] : V3{}, x = p.position(first + i);
    auto v = p.velocity(first + i);
    if (push.closes) v = boris_velocity(v, electric, push.magnetic, charge_mass, p.kick_of(tag));
    const double square = dot(v, v);
    require(is_finite(square), "Nonfinite particle velocity");
    sum[0] += weight * species.charge;
    sum[1] += .5 * species.mass * weight * square;
    if (push.electric) v = boris_velocity(v, electric, push.magnetic, charge_mass, .5 * push.dt);
    for (int d = 0; d < 3; ++d) {
      out.x[d][i] = x[d];
      out.v[d][i] = v[d];
    }
    out.weight[i] = weight;
    out.tag[i] = tag & ~p.own_kick;
    out.home[i] = -1;
    out.stops[i] = {i, flight_unfinished, cell, 0, push.dt};
  }
  out.stopped = count;
}
void sample_moments(const PushedBlock &block, int count, double *moments, std::size_t species) {
  for (int i = 0; i < count; ++i)
    if (block.home[i] >= 0)
      add_moments(block.weight[i], {block.v[0][i], block.v[1][i], block.v[2][i]},
                  moments + (block.home[i] * species + ParticleStore::species_of(block.tag[i])) * 7);
}
int settle_scalar(const PushedBlock &block, int count, ParticleStore &out, std::size_t first, FaceLoad *load) {
  auto to = first;
  for (int i = 0; i < count; ++i) {
    if (block.home[i] < 0) continue;
    for (int d = 0; d < 3; ++d) {
      out.x[d][to] = block.x[d][i];
      out.v[d][to] = block.v[d][i];
    }
    out.weight[to] = block.weight[i];
    out.tag[to++] = block.tag[i];
    for (int k = 0; k < 4 && load; ++k) load[block.home[i]][k] += block.share[i][k];
  }
  return static_cast<int>(to - first);
}
} // namespace
bool vector_kernels() { return vector_allowed && cpu_has_vectors(); }
void allow_vector_kernels(bool on) { vector_allowed = on; }
const char *kernel_name() { return vector_kernels() ? "avx512" : "scalar"; }

void KickTable::set(int i, double charge_mass, double dt, const V3 &magnetic) {
  if (dot(magnetic, magnetic) == 0) {
    factor[i] = charge_mass * dt;
    return;
  }
  factor[i] = .5 * charge_mass * dt;
  const auto t = factor[i] * magnetic, s = (2 / (1 + dot(t, t))) * t;
  for (int d = 0; d < 3; ++d) {
    half[d][i] = t[d];
    turn[d][i] = s[d];
  }
}
Push::Push(const ParticleSet &set, const std::vector<V3> *field, double step, bool close, int *count)
    : mesh(set.mesh), particles(set.particles), physics(set.physics), electric(field), magnetic(set.magnetic()), dt(step),
      closes(close), crossings(count), vector(vector_kernels() && physics.species.size() <= 8),
      rotates(dot(magnetic, magnetic) != 0) {
  if (!vector) return;
  for (int d = 0; d < 3; ++d) extent = std::max({extent, std::abs(mesh.lower[d]), std::abs(mesh.upper[d])});
  extent *= 1 + 1e-6; // a particle may lie outside its cell by the walk tolerance
  for (std::size_t k = 0; k < physics.species.size(); ++k) {
    const auto &s = physics.species[k];
    charge_mass[k] = s.charge / s.mass;
    charge[k] = s.charge;
    half_mass[k] = .5 * s.mass;
    closing.set(static_cast<int>(k), charge_mass[k], particles.end_kick, magnetic);
    opening.set(static_cast<int>(k), charge_mass[k], .5 * dt, magnetic);
  }
}

#ifndef TALUS_AVX512
void trace_flights(Flight *, int, const Mesh &, const std::vector<ParticleWallState> &, int *) { throw std::logic_error("No vector kernels in this build"); }
void push_particles(const Push &push, std::size_t first, int count, PushedBlock &out, std::array<double, 2> &sum) {
  push_scalar(push, first, count, out, sum);
}
int settle_particles(const PushedBlock &block, int count, ParticleStore &out, std::size_t first, FaceLoad *load, double *moments,
                     std::size_t species) {
  if (moments) sample_moments(block, count, moments, species);
  return settle_scalar(block, count, out, first, load);
}
void deposit_particles(const ParticleStore &, std::size_t, const Mesh &, const std::vector<double> &, std::vector<FaceLoad> &) {
  throw std::logic_error("No vector kernels in this build");
}
#else
namespace {
static_assert(offsetof(WalkCell, slope) == 0 && offsetof(WalkCell, x0) == 96 &&
                  offsetof(WalkCell, walk_error_scale) == 120,
              "The vector kernels read slope, x0 and walk_error_scale as two rows");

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
// The tags of up to eight particles. The unused lanes repeat the first one, so that they pass every check.
struct Tags {
  __m512i word, species;
  __m256i cell;
  __mmask8 own_kick;
};
TALUS_VECTOR inline Tags load_tags(const std::uint64_t *tags, __mmask8 used) {
  using Store = ParticleStore;
  __m512i word = _mm512_loadu_si512(tags);
  if (used != 0xff) word = _mm512_mask_broadcastq_epi64(word, static_cast<__mmask8>(~used), _mm512_castsi512_si128(word));
  return {word,
          _mm512_and_epi64(_mm512_srli_epi64(word, Store::cell_bits), _mm512_set1_epi64((1ll << Store::species_bits) - 1)),
          _mm512_cvtepi64_epi32(_mm512_and_epi64(word, _mm512_set1_epi64((1ll << Store::cell_bits) - 1))),
          _mm512_mask_test_epi64_mask(used, word, _mm512_set1_epi64(Store::own_kick))};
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
struct FlightRow {
  __m512d x[3], v[3], remaining;
  __m256i cell, crossings, index;
};
struct Step {
  __mmask8 stays, crosses;             // the rest of the live flights is for the scalar walk
  __m512d endpoint[3], barycentric[4]; // of those that stay in the cell
  FlightRow next;                      // those that pass into the next one
};
inline __m256i *lanes(int *p) { return reinterpret_cast<__m256i *>(p); }
inline const __m256i *lanes(const int *p) { return reinterpret_cast<const __m256i *>(p); }
inline void prefetch(const void *p) { _mm_prefetch(static_cast<const char *>(p), _MM_HINT_T0); }
inline void prefetch(const WalkCell &c) {
  prefetch(static_cast<const void *>(&c));
  prefetch(static_cast<const void *>(c.slope[2].data()));
}
// Of two faces that a flight may leave through, i becomes the nearer one: that with the smaller
// quotient above / drop. Compare products and divide only once, for the nearest of all. The order of the
// rounded quotients is certain unless the products agree to 1e-13.
TALUS_VECTOR __attribute__((always_inline)) inline __mmask8 second_is_nearer(__m512d *above, __m512d *drop, int i, int j,
                                                                             __mmask8 both, __mmask8 &tie) {
  const __m512d first = _mm512_mul_pd(above[i], drop[j]), second = _mm512_mul_pd(above[j], drop[i]);
  tie |= _mm512_mask_cmp_pd_mask(both, _mm512_abs_pd(_mm512_sub_pd(first, second)),
                                 _mm512_mul_pd(first, _mm512_set1_pd(1e-13)), _CMP_LE_OQ);
  const __mmask8 yes = _mm512_cmp_pd_mask(second, first, _CMP_LT_OQ);
  above[i] = _mm512_mask_mov_pd(above[i], yes, above[j]);
  drop[i] = _mm512_mask_mov_pd(drop[i], yes, drop[j]);
  return yes;
}
// One pass of the loop in trace_to_event for up to eight flights.
TALUS_VECTOR __attribute__((always_inline)) inline void step(const Mesh &mesh, const int *cell, double extent,
                                                             const FlightRow &f, __mmask8 live, Step &out) {
  const __m512d zero = _mm512_setzero_pd(), one = _mm512_set1_pd(1);
  CellRows c;
  load_cells(mesh.walk_cells.data(), cell, c);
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
  // Beyond the band a negative b is a hit with a - b > 0. The other faces are farther than any hit.
  __mmask8 hit[4], tie = 0;
  __m512d above[4], drop[4];
  for (int i = 0; i < 4; ++i) {
    hit[i] = _mm512_cmp_pd_mask(b[i], zero, _CMP_LT_OQ);
    clear = _mm512_mask_cmp_pd_mask(clear, _mm512_abs_pd(b[i]), band, _CMP_GT_OQ);
    above[i] = _mm512_mask_max_pd(one, hit[i], a[i], zero);
    drop[i] = _mm512_mask_sub_pd(_mm512_set1_pd(.25), hit[i], a[i], b[i]);
  }
  clear = _mm256_mask_cmplt_epi32_mask(clear, f.crossings, _mm256_set1_epi32(100000));
  const __mmask8 leaves = (hit[0] | hit[1] | hit[2] | hit[3]) & clear;
  const __mmask8 first = second_is_nearer(above, drop, 0, 1, hit[0] & hit[1], tie);
  const __mmask8 second = second_is_nearer(above, drop, 2, 3, hit[2] & hit[3], tie);
  const __mmask8 upper = second_is_nearer(above, drop, 0, 2, (hit[0] | hit[1]) & (hit[2] | hit[3]), tie);
  out.stays = clear & ~leaves;
  out.crosses = leaves & ~tie;
  if (out.stays) barycentric(c, out.endpoint, out.barycentric);
  if (!out.crosses) return;
  const __m256i pair = _mm256_maskz_set1_epi32(upper, 2);
  const __m256i face = _mm256_mask_add_epi32(pair, (first & ~upper) | (second & upper), pair, _mm256_set1_epi32(1));
  const __m512d fraction = _mm512_div_pd(above[0], drop[0]);
  out.next.cell = _mm256_mmask_i32gather_epi32(_mm256_set1_epi32(-1), out.crosses,
                                               _mm256_add_epi32(_mm256_slli_epi32(f.cell, 2), face), mesh.walk_links.data(), 4);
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
TALUS_VECTOR inline bool within(__m512i index, std::size_t size) {
  return _mm512_cmplt_epu64_mask(index, _mm512_set1_epi64(static_cast<long long>(size))) == 0xff;
}
TALUS_VECTOR inline __m512d by_species(__m512i species, const double *table) {
  return _mm512_permutexvar_pd(species, _mm512_loadu_pd(table));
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
// Where up to eight flights came to rest, by lane.
struct alignas(64) RestingGroup {
  double x[3][8], barycentric[4][8];
};
// Follow the n flights of the list, eight at a time, until each has come to rest or is left for
// trace_to_event. The velocity does not change on the way.
template <class Sink> TALUS_VECTOR void walk(FlightList &list, int n, const Mesh &mesh, double extent, Sink &sink) {
  while (n > 0) {
    // The unused lanes of the last group repeat its first cell.
    for (int j = n; j & 7; ++j) list.cell[j] = list.cell[n & ~7];
    for (int j = 0; j < n; ++j) prefetch(mesh.walk_cells[list.cell[j]]);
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
      step(mesh, list.cell + k, extent, f, live, s);
      // Read the list before append reuses its place.
      if (s.stays) {
        RestingGroup group;
        for (int d = 0; d < 3; ++d) _mm512_store_pd(group.x[d], s.endpoint[d]);
        for (int i = 0; i < 4; ++i) _mm512_store_pd(group.barycentric[i], s.barycentric[i]);
        for (__mmask8 m = s.stays; m; m &= m - 1) {
          const int lane = __builtin_ctz(m), j = k + lane;
          sink.rest(list.index[j], list.cell[j], list.crossings[j], group, lane);
        }
      }
      for (__mmask8 m = live & ~(s.stays | s.crosses); m; m &= m - 1) sink.stop(list, k + __builtin_ctz(m));
      if (s.crosses) next = append(list, next, s.next, s.crosses);
    }
    n = next;
  }
}
struct FlightSink {
  Flight *flights;
  const Mesh &mesh;
  int *terminal;
  void rest(int i, int cell, int crossed, const RestingGroup &group, int lane) {
    auto &f = flights[i];
    for (int d = 0; d < 3; ++d) f.x[d] = group.x[d][lane];
    f.remaining = 0;
    f.crossings = crossed + 1;
    f.cell = cell;
    terminal[i] = -1;
    if (const auto owned = static_cast<int>(mesh.cells.size()); cell >= owned) {
      const auto home = mesh.halo_home[cell - owned];
      f.cell = home.cell;
      terminal[i] = 4 + home.rank;
    }
  }
  void stop(const FlightList &list, int j) {
    auto &f = flights[list.index[j]];
    for (int d = 0; d < 3; ++d) f.x[d] = list.x[d][j];
    f.remaining = list.remaining[j];
    f.crossings = list.crossings[j];
    f.cell = list.cell[j];
  }
};
struct BlockSink {
  const Push &push;
  PushedBlock &out;
  void rest(int i, int cell, int crossed, const RestingGroup &group, int lane) {
    for (int d = 0; d < 3; ++d) out.x[d][i] = group.x[d][lane];
    if (const auto owned = static_cast<int>(push.mesh.cells.size()); cell >= owned) {
      const auto home = push.mesh.halo_home[cell - owned];
      return stop({i, 4 + home.rank, home.cell, crossed + 1, 0});
    }
    out.tag[i] = ParticleStore::with_cell(out.tag[i], cell);
    out.home[i] = cell;
    const double q = out.weight[i] * push.charge[ParticleStore::species_of(out.tag[i])];
    for (int k = 0; k < 4; ++k) out.share[i][k] = q * group.barycentric[k][lane];
    count_crossings(push, cell, crossed);
  }
  void stop(const FlightList &list, int j) {
    for (int d = 0; d < 3; ++d) out.x[d][list.index[j]] = list.x[d][j];
    stop({list.index[j], flight_unfinished, list.cell[j], list.crossings[j], list.remaining[j]});
  }
  void stop(const PushedBlock::Stop &s) {
    out.home[s.index] = -1;
    out.stops[out.stopped++] = s;
    prefetch(static_cast<const void *>(&push.particles.record(out.tag[s.index])));
  }
};
struct KickLanes {
  __m512d factor, half[3], turn[3];
};
TALUS_VECTOR inline KickLanes by_species(__m512i species, const KickTable &table, bool rotates) {
  KickLanes k;
  k.factor = by_species(species, table.factor);
  for (int d = 0; d < 3 && rotates; ++d) {
    k.half[d] = by_species(species, table.half[d]);
    k.turn[d] = by_species(species, table.turn[d]);
  }
  return k;
}
// The closing kicks of eight particles of which some have their own.
TALUS_VECTOR KickLanes own_kicks(__m512i word, const Push &push) {
  alignas(64) std::uint64_t tag[8];
  _mm512_store_si512(tag, word);
  KickTable table;
  for (int j = 0; j < 8; ++j)
    table.set(j, push.charge_mass[ParticleStore::species_of(tag[j])], push.particles.kick_of(tag[j]), push.magnetic);
  return by_species(_mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7), table, push.rotates);
}
TALUS_VECTOR inline void add_cross(const __m512d *a, const __m512d *b, const __m512d *to, __m512d *out) {
  for (int d = 0; d < 3; ++d) {
    const int i = (d + 1) % 3, j = (d + 2) % 3;
    out[d] = _mm512_add_pd(to[d], _mm512_sub_pd(_mm512_mul_pd(a[i], b[j]), _mm512_mul_pd(a[j], b[i])));
  }
}
// boris_velocity
TALUS_VECTOR inline void kick(__m512d *v, const __m512d *electric, const KickLanes &k, bool rotates) {
  if (!rotates) {
    for (int d = 0; d < 3; ++d) v[d] = _mm512_add_pd(v[d], _mm512_mul_pd(k.factor, electric[d]));
    return;
  }
  __m512d push[3], minus[3], prime[3], turned[3];
  for (int d = 0; d < 3; ++d) {
    push[d] = _mm512_mul_pd(k.factor, electric[d]);
    minus[d] = _mm512_add_pd(v[d], push[d]);
  }
  add_cross(minus, k.half, minus, prime);
  add_cross(prime, k.turn, minus, turned);
  for (int d = 0; d < 3; ++d) v[d] = _mm512_add_pd(turned[d], push[d]);
}
} // namespace

TALUS_VECTOR void trace_flights(Flight *flights, int count, const Mesh &mesh, const std::vector<ParticleWallState> &walls, int *terminal) {
  FlightList list;
  int n = 0;
  double extent = 0;
  for (int d = 0; d < 3; ++d) extent = std::max({extent, std::abs(mesh.lower[d]), std::abs(mesh.upper[d])});
  for (int i = 0; i < count; ++i) {
    const auto &f = flights[i];
    terminal[i] = f.remaining > 0 ? flight_unfinished : -1;
    if (terminal[i] == -1 || f.cell < 0 || f.cell >= static_cast<int>(mesh.cells.size())) continue;
    if (f.wall_state >= 0 && walls[f.wall_state].wall_mode != 0) continue; // it moves along its wall
    for (int d = 0; d < 3; ++d) {
      list.x[d][n] = f.x[d];
      list.v[d][n] = f.v[d];
    }
    list.remaining[n] = f.remaining;
    list.cell[n] = f.cell;
    list.crossings[n] = f.crossings;
    list.index[n++] = i;
  }
  FlightSink sink{flights, mesh, terminal};
  walk(list, n, mesh, extent * (1 + 1e-6), sink); // a particle may lie outside its cell by the walk tolerance
}

TALUS_VECTOR static void push_vector(const Push &push, std::size_t first, int count, PushedBlock &out, std::array<double, 2> &sum) {
  const auto &p = push.particles;
  const auto *cells = push.mesh.walk_cells.data();
  const double *columns[7], *&weights = columns[6]; // x, v, weight
  for (int d = 0; d < 3; ++d) {
    columns[d] = p.x[d].data() + first;
    columns[3 + d] = p.v[d].data() + first;
  }
  weights = p.weight.data() + first;
  const std::uint64_t *tag = p.tag.data() + first;
  for (int i = 0; i < count; ++i) {
    prefetch(cells[p.cell_of(tag[i])]);
    if (tag[i] & p.own_kick) prefetch(static_cast<const void *>(&p.record(tag[i])));
  }
  // Those that leave their cell, or come near its faces, in a list for walk.
  FlightList list;
  int n = 0;
  const __m512d zero = _mm512_setzero_pd(), dt = _mm512_set1_pd(push.dt);
  for (int k = 0; k < count; k += 8) {
    for (const auto *column : columns) prefetch(static_cast<const void *>(column + k + flight_block));
    prefetch(static_cast<const void *>(tag + k + flight_block));
    const __mmask8 used = first_lanes(count - k);
    __m512d x[3], v[3];
    for (int d = 0; d < 3; ++d) {
      x[d] = _mm512_loadu_pd(columns[d] + k);
      v[d] = _mm512_loadu_pd(columns[3 + d] + k);
    }
    const __m512d weight = _mm512_loadu_pd(weights + k);
    const auto tags = load_tags(tag + k, used);
    require(within(tags.cell, push.mesh.cells.size()), "Invalid particle walk cell");
    require(within(tags.species, push.physics.species.size()), "Invalid particle species");
    int *cell = out.home + k;
    _mm256_store_si256(lanes(cell), tags.cell);
    __m512d electric[3];
    if (push.electric) load_vectors(*push.electric, cell, electric);
    if (push.closes)
      kick(v, electric, tags.own_kick ? own_kicks(tags.word, push) : by_species(tags.species, push.closing, push.rotates),
           push.rotates);
    const __m512d square = _mm512_add_pd(
        _mm512_add_pd(_mm512_mul_pd(v[0], v[0]), _mm512_mul_pd(v[1], v[1])), _mm512_mul_pd(v[2], v[2]));
    require(_mm512_mask_cmp_pd_mask(used, square, _mm512_set1_pd(std::numeric_limits<double>::infinity()), _CMP_LT_OQ) == used,
            "Nonfinite particle velocity");
    const __m512d q = _mm512_mul_pd(weight, by_species(tags.species, push.charge));
    alignas(64) double carried[8], kinetic[8];
    _mm512_store_pd(carried, q);
    _mm512_store_pd(kinetic, _mm512_mul_pd(_mm512_mul_pd(by_species(tags.species, push.half_mass), weight), square));
    for (int j = 0; j < std::min(8, count - k); ++j) {
      sum[0] += carried[j];
      sum[1] += kinetic[j];
    }
    if (push.electric) kick(v, electric, by_species(tags.species, push.opening, push.rotates), push.rotates);

    // Most particles stay in their cell. One that ends well inside also does so by the test of step(), which
    // rounds differently. That it began there has been checked when its charge was deposited.
    CellRows c;
    load_cells(cells, cell, c);
    __m512d end[3], w[4], path = zero;
    for (int d = 0; d < 3; ++d) {
      const __m512d advance = _mm512_mul_pd(dt, v[d]);
      end[d] = _mm512_add_pd(x[d], advance);
      path = _mm512_max_pd(path, _mm512_abs_pd(advance));
    }
    barycentric(c, end, w);
    const __m512d bound = _mm512_mul_pd(c.scale, _mm512_add_pd(_mm512_set1_pd(1 + push.extent), path));
    const __m512d margin = _mm512_max_pd(_mm512_add_pd(bound, bound), _mm512_set1_pd(2e-12));
    __mmask8 stays = _mm512_mask_cmp_pd_mask(used, c.scale, zero, _CMP_GT_OQ);
    stays = _mm512_mask_cmp_pd_mask(stays, bound, _mm512_set1_pd(.01), _CMP_LT_OQ);
    stays = _mm512_mask_cmp_pd_mask(stays, _mm512_min_pd(_mm512_min_pd(w[0], w[1]), _mm512_min_pd(w[2], w[3])),
                                    margin, _CMP_GT_OQ);
    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, w[i]);
    __m256d share[8];
    split_vectors(w, share);
    for (int j = 0; j < 8; ++j) _mm256_store_pd(out.share[k + j].data(), share[j]);
    for (int d = 0; d < 3; ++d) {
      _mm512_store_pd(out.x[d] + k, end[d]);
      _mm512_store_pd(out.v[d] + k, v[d]);
    }
    _mm512_store_pd(out.weight + k, weight);
    _mm512_store_si512(out.tag + k, _mm512_andnot_epi64(_mm512_set1_epi64(p.own_kick), tags.word));
    if (const __mmask8 moves = used & ~stays) {
      FlightRow f;
      for (int d = 0; d < 3; ++d) {
        f.x[d] = x[d];
        f.v[d] = v[d];
      }
      f.remaining = dt;
      f.cell = tags.cell;
      f.crossings = _mm256_setzero_si256();
      f.index = _mm256_add_epi32(_mm256_set1_epi32(k), _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7));
      n = append(list, n, f, moves);
    }
  }
  out.stopped = 0;
  BlockSink sink{push, out};
  walk(list, n, push.mesh, push.extent, sink);
  std::sort(out.stops, out.stops + out.stopped, [](const auto &a, const auto &b) { return a.index < b.index; });
}
void push_particles(const Push &push, std::size_t first, int count, PushedBlock &out, std::array<double, 2> &sum) {
  (push.vector ? push_vector : push_scalar)(push, first, count, out, sum);
}

namespace {
// The lanes of each group of a block that stay, moved to the front, and how many stay before the group.
struct KeptLanes {
  __m512i from[flight_block / 8];
  int before[flight_block / 8 + 1];
  int groups;
};
TALUS_VECTOR inline void close_up(const void *column, void *to, const KeptLanes &kept) {
  for (int g = 0; g < kept.groups; ++g)
    _mm512_storeu_si512(static_cast<std::uint64_t *>(to) + kept.before[g],
                        _mm512_permutexvar_epi64(kept.from[g], _mm512_load_si512(static_cast<const std::uint64_t *>(column) + 8 * g)));
}
TALUS_VECTOR int settle_vector(const PushedBlock &block, int count, ParticleStore &out, std::size_t first, FaceLoad *load) {
  if (load) { // in storage order; neighbors mostly share a cell
    int cell = -1;
    __m256d sum = _mm256_setzero_pd();
    for (int i = 0; i < count; ++i) {
      if (block.home[i] != cell) {
        if (block.home[i] < 0) continue;
        if (cell >= 0) _mm256_storeu_pd(load[cell].data(), sum);
        cell = block.home[i];
        sum = _mm256_loadu_pd(load[cell].data());
      }
      sum = _mm256_add_pd(sum, _mm256_load_pd(block.share[i].data()));
    }
    if (cell >= 0) _mm256_storeu_pd(load[cell].data(), sum);
  }
  KeptLanes kept;
  kept.groups = (count + 7) / 8;
  kept.before[0] = 0;
  for (int g = 0; g < kept.groups; ++g) {
    const __mmask8 stay = _mm256_mask_cmpge_epi32_mask(first_lanes(count - 8 * g), _mm256_load_si256(lanes(block.home + 8 * g)),
                                                       _mm256_setzero_si256());
    kept.from[g] = _mm512_maskz_compress_epi64(stay, _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7));
    kept.before[g + 1] = kept.before[g] + __builtin_popcount(stay);
  }
  // One column after the other: consecutive stores share a cache line.
  for (int d = 0; d < 3; ++d) close_up(block.x[d], out.x[d].data() + first, kept);
  for (int d = 0; d < 3; ++d) close_up(block.v[d], out.v[d].data() + first, kept);
  close_up(block.weight, out.weight.data() + first, kept);
  close_up(block.tag, out.tag.data() + first, kept);
  return kept.before[kept.groups];
}
} // namespace
int settle_particles(const PushedBlock &block, int count, ParticleStore &out, std::size_t first, FaceLoad *load, double *moments,
                     std::size_t species) {
  if (moments) sample_moments(block, count, moments, species);
  return (vector_kernels() ? settle_vector : settle_scalar)(block, count, out, first, load);
}

TALUS_VECTOR void deposit_particles(const ParticleStore &p, std::size_t first, const Mesh &mesh, const std::vector<double> &charge,
                                    std::vector<FaceLoad> &load) {
  require(charge.size() <= 8, "The vector kernels hold at most eight species");
  std::array<double, 8> table{};
  std::copy(charge.begin(), charge.end(), table.begin());
  const auto *cells = mesh.walk_cells.data();
  alignas(32) int cell[8];
  for (std::size_t k = first; k < p.size(); k += 8) {
    const int n = static_cast<int>(std::min<std::size_t>(8, p.size() - k));
    const __mmask8 used = first_lanes(n);
    const __m512d x[3] = {_mm512_loadu_pd(&p.x[0][k]), _mm512_loadu_pd(&p.x[1][k]), _mm512_loadu_pd(&p.x[2][k])};
    const auto tags = load_tags(&p.tag[k], used);
    require(within(tags.cell, mesh.cells.size()), "Invalid deposition cell");
    require(within(tags.species, charge.size()), "Invalid particle species");
    _mm256_store_si256(lanes(cell), tags.cell);
    CellRows c;
    load_cells(cells, cell, c);
    __m512d w[4];
    barycentric(c, x, w);
    __mmask8 inside = used;
    for (int i = 0; i < 4; ++i) inside = _mm512_mask_cmp_pd_mask(inside, w[i], _mm512_set1_pd(-1e-9), _CMP_GE_OQ);
    for (int j = 0; j < n && inside != used; ++j) node_shares(cells[cell[j]], p.position(k + j));
    const __m512d q = _mm512_mul_pd(_mm512_loadu_pd(&p.weight[k]), by_species(tags.species, table.data()));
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
#endif
} // namespace ps
