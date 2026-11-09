#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>

namespace ps {
// Inspect the IEEE exponent as an integer: unlike isfinite, this guard must
// also work in callers compiled with finite-math-only / Intel's fast model.
inline bool is_finite(double value) noexcept {
  static_assert(sizeof(double) == sizeof(std::uint64_t) &&
                    std::numeric_limits<double>::is_iec559,
                "plasmasim requires IEEE binary64");
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof bits);
  return (bits & UINT64_C(0x7ff0000000000000)) != UINT64_C(0x7ff0000000000000);
}
// std::max(0, NaN) silently returns zero. Error accumulators must fail instead.
inline double finite_max(double a, double b) noexcept {
  return is_finite(a) && is_finite(b) ? std::max(a, b)
                                     : std::numeric_limits<double>::infinity();
}
} // namespace ps
