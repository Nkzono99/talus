#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace ps {
// Inspect the IEEE exponent as an integer: unlike isfinite, this guard must
// also work in callers compiled with finite-math-only / Intel's fast model.
inline bool is_finite(double value) noexcept {
  static_assert(sizeof(double) == sizeof(std::uint64_t) &&
                    std::numeric_limits<double>::is_iec559,
                "talus requires IEEE binary64");
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof bits);
  return (bits & UINT64_C(0x7ff0000000000000)) != UINT64_C(0x7ff0000000000000);
}
// std::max(0, NaN) silently returns zero. Error accumulators must fail instead.
inline double finite_max(double a, double b) noexcept {
  return is_finite(a) && is_finite(b) ? std::max(a, b)
                                     : std::numeric_limits<double>::infinity();
}
// Running charge total. Every macroparticle of a species adds the same charge, so a plain double
// rounds each addition the same way and the error grows with the number of events, not with its
// square root: 1e-8 after 1e9 events. Carry the lost low part along (Neumaier 1974). Needs value
// semantics from the compiler (-fp-model=precise, no -ffast-math).
class ChargeSum {
  double total = 0, lost = 0;

public:
  ChargeSum(double value = 0) noexcept : total(value) {}
  // Both parts, for a checkpoint: the sum continued from its rounded value differs in the last bits.
  ChargeSum(double high, double low) noexcept : total(high), lost(low) {}
  double high() const noexcept { return total; }
  double low() const noexcept { return lost; }
  operator double() const noexcept { return total + lost; }
  ChargeSum &operator+=(double value) noexcept {
    const double next = total + value;
    lost += std::abs(total) >= std::abs(value) ? (total - next) + value : (value - next) + total;
    total = next;
    return *this;
  }
  ChargeSum &operator-=(double value) noexcept { return *this += -value; }
};
} // namespace ps
