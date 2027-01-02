#pragma once
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <pcg_random.hpp>
#include <stdexcept>

namespace ps {
// Logical little-endian words, not an object-memory image. The immutable stream
// is reconstructed from particle ID, saving 16 bytes per particle versus pcg64.
using RandomState = std::array<std::uint64_t, 2>;
inline constexpr const char *random_algorithm = "pcg64-xsl-rr-128-64/streams-v1";
class Random : private pcg64 {
public:
  using Wide = pcg64::state_type;
  explicit Random(std::uint64_t seed, Wide sequence = Wide(0)) : pcg64(Wide(seed), sequence) {}
  std::uint64_t bits() { return pcg64::operator()(); }
  static double uniform_from_bits(std::uint64_t value) {
    // Midpoints of 2^52 bins: exactly representable and strictly inside (0,1).
    return (static_cast<double>(value >> 12) + .5) * 0x1.0p-52;
  }
  double uniform() { return uniform_from_bits(bits()); }
  double normal() {
    const double a = uniform(), b = uniform();
    return std::sqrt(-2 * std::log(a)) * std::cos(6.28318530717958647692 * b);
  }
  Wide stream_id() const { return pcg64::increment() >> 1; }
  RandomState state() const {
    return {static_cast<std::uint64_t>(state_), static_cast<std::uint64_t>(state_ >> 64)};
  }
  static Random from_state(const RandomState &saved, Wide sequence) {
    Random rng(0, sequence);
    // Only the binary state adapter uses a protected upstream member. The
    // upstream recurrence, permutation, seeding and stream code stay unchanged.
    rng.state_ = (Wide(saved[1]) << 64) | Wide(saved[0]);
    return rng;
  }
  static Random particle(std::uint64_t seed, std::uint64_t id) {
    return Random(seed, particle_stream(id));
  }
  static Random restore_particle(std::uint64_t id, const RandomState &saved) {
    return from_state(saved, particle_stream(id));
  }
  static Random initial(std::uint64_t seed, std::uint64_t cell, std::uint64_t sample) {
    check32(cell);
    check32(sample);
    return Random(seed, (Wide(2) << 98) | (Wide(cell) << 32) | Wide(sample));
  }
  // Domain zero is reserved for initial count rounding, separate from positions.
  static Random initial_count(std::uint64_t seed, std::uint64_t cell) {
    check32(cell);
    return Random(seed, Wide(cell));
  }
  static Random resample(std::uint64_t seed, std::uint64_t parent, std::uint64_t counter) {
    check32(counter);
    // Domain four, parent ID and destination cell's persistent birth ordinal.
    return Random(seed, (Wide(4) << 98) | (Wide(counter) << 64) | Wide(parent));
  }
  static Random source(std::uint64_t seed, std::uint64_t cell, int face, std::uint64_t step) {
    check32(cell);
    if (face < 0 || face >= 4)
      throw std::out_of_range("Invalid random source face");
    // Disjoint fields: domain[99:98], step[97:34], cell[33:2], face[1:0].
    return Random(seed, (Wide(3) << 98) | (Wide(step) << 34) | (Wide(cell) << 2) | Wide(face));
  }

private:
  // Secondary electrons use numbers from 2^63 on in the step of their birth, which no ID reaches.
  static Wide particle_stream(std::uint64_t id) { return (Wide(1) << 98) | Wide(id); }
  static void check32(std::uint64_t value) {
    if (value > std::numeric_limits<std::uint32_t>::max())
      throw std::out_of_range("Random stream key exceeds 32-bit cell/sample ID");
  }
};
} // namespace ps
