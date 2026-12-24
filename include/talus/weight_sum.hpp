#pragma once
#include "types.hpp"
#include <cstring>

namespace ps {
// Exact nonnegative binary64 sum in base 2^32, units 2^-1074. Normalize
// before MPI: at most INT_MAX ranks * (2^32-1) fits in an unsigned 64-bit limb.
// Final conversion is round-to-nearest/even, including subnormals and ties.
class WeightSum {
  std::array<std::uint64_t, 68> limb{};
  std::uint32_t pending = 0;
  void carry() {
    for (std::size_t i = 0; i + 1 < limb.size(); ++i) {
      limb[i + 1] += limb[i] >> 32;
      limb[i] &= 0xffffffffULL;
    }
    require(limb.back() <= 0xffffffffULL, "Weight sum accumulator overflow");
    pending = 0;
  }

public:
  void add(double x) {
    require(is_finite(x) && x >= 0, "Weight sum needs finite nonnegative values");
    std::uint64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    const unsigned exponent = (bits >> 52) & 2047;
    std::uint64_t mantissa = bits & 0xfffffffffffffULL;
    if (exponent)
      mantissa |= std::uint64_t{1} << 52;
    const unsigned shift = exponent ? exponent - 1 : 0, index = shift / 32, offset = shift % 32;
    const std::uint64_t low = mantissa & 0xffffffffULL, high = mantissa >> 32;
    limb[index] += (low << offset) & 0xffffffffULL;
    limb[index + 1] += (low << offset) >> 32;
    limb[index + 1] += (high << offset) & 0xffffffffULL;
    limb[index + 2] += (high << offset) >> 32;
    if (++pending == 1048576)
      carry();
  }
  using Limbs = std::array<std::uint64_t, 68>;
  // The exact sum, for a reduction of many sums at once and for a checkpoint. Limbs of
  // different ranks may be added before they are read back.
  const Limbs &limbs() {
    carry();
    return limb;
  }
  static WeightSum from(const Limbs &values) {
    WeightSum result;
    result.limb = values;
    result.carry();
    return result;
  }
  double global(MPI_Comm comm) {
    carry();
    MPI_Allreduce(MPI_IN_PLACE, limb.data(), static_cast<int>(limb.size()), MPI_UINT64_T, MPI_SUM,
                  comm);
    return value();
  }
  double value() {
    carry();
    int top = static_cast<int>(32 * limb.size()) - 1;
    const auto bit = [&](int i) { return (limb[i / 32] >> (i % 32)) & 1; };
    while (top >= 0 && !bit(top))
      --top;
    if (top < 0)
      return 0;
    const int shift = std::max(0, top - 52);
    std::uint64_t mantissa = 0;
    for (int i = top; i >= shift; --i)
      mantissa = (mantissa << 1) | bit(i);
    if (shift > 0 && bit(shift - 1)) {
      bool sticky = false;
      for (int i = 0; i < shift - 1 && !sticky; ++i)
        sticky = bit(i);
      if (sticky || (mantissa & 1))
        ++mantissa;
    }
    const double value = std::ldexp(static_cast<double>(mantissa), shift - 1074);
    require(is_finite(value), "Total particle weight overflows binary64");
    return value;
  }
};
} // namespace ps
