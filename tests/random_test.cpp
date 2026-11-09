#include "plasmasim/random.hpp"
#include "plasmasim/numeric.hpp"
#include <iostream>
#include <set>
#include <sstream>
#include <type_traits>
#include <vector>

namespace {
void check(bool okay, const char *message) {
  if (!okay)
    throw std::runtime_error(message);
}
using Wide = ps::Random::Wide;
std::pair<std::uint64_t, std::uint64_t> words(Wide value) {
  return {static_cast<std::uint64_t>(value >> 64), static_cast<std::uint64_t>(value)};
}
void reference_sequence() {
  // Upstream test-high/expected/check-pcg64.out, seed=42, stream=54.
  constexpr std::uint64_t golden[] = {0x86b1da1d72062b68ULL, 0x1304aa46c9853d39ULL,
                                      0xa3670e9e0dd50358ULL, 0xf9090e529a7dae00ULL,
                                      0xc85b9fd837996f2cULL, 0x606121f8e3919196ULL};
  ps::Random rng(42, Wide(54));
  for (auto expected : golden)
    check(rng.bits() == expected, "PCG64 upstream known-answer mismatch");
  const Wide sequence = (Wide(0x7edcba9876543210ULL) << 64) | Wide(0xfedcba9876543210ULL);
  pcg64 upstream(Wide(123456789), sequence);
  ps::Random adapter(123456789, sequence);
  for (int i = 0; i < 10000; ++i)
    check(adapter.bits() == upstream(), "Adapter differs from pcg64");
  const auto snapshot = adapter.state();
  std::ostringstream output;
  output << upstream;
  std::istringstream input(output.str());
  using pcg_extras::operator>>;
  Wide multiplier, increment, state;
  input >> multiplier >> increment >> state;
  check(bool(input) && increment == ((sequence << 1) | Wide(1)) &&
            state == ((Wide(snapshot[1]) << 64) | Wide(snapshot[0])),
        "Binary adapter differs from upstream stream serialization");
  auto restored = ps::Random::from_state(snapshot, sequence);
  for (int i = 0; i < 4096; ++i)
    check(restored.bits() == upstream(), "128-bit state did not round-trip");
  auto zero = ps::Random::from_state({0, 0}, sequence);
  check(zero.state() == ps::RandomState{0, 0}, "Zero internal state is valid");
  auto full = ps::Random::from_state({UINT64_MAX, UINT64_MAX}, sequence);
  check(full.state() == ps::RandomState{UINT64_MAX, UINT64_MAX}, "High state bits were truncated");
}
void streams_and_parallel() {
  std::set<std::pair<std::uint64_t, std::uint64_t>> ids;
  const auto insert = [&](const ps::Random &rng) {
    check(ids.insert(words(rng.stream_id())).second, "Stream identity collision");
  };
  for (auto id : {std::uint64_t(0), std::uint64_t(1), std::uint64_t(1) << 63, UINT64_MAX})
    insert(ps::Random::particle(42, id));
  for (auto cell : {std::uint64_t(0), std::uint64_t(1), std::uint64_t(UINT32_MAX)}) {
    for (auto sample : {std::uint64_t(0), std::uint64_t(1), std::uint64_t(UINT32_MAX)})
      insert(ps::Random::initial(42, cell, sample));
    for (int face = 0; face < 4; ++face)
      for (auto step : {std::uint64_t(0), std::uint64_t(1), std::uint64_t(1) << 63, UINT64_MAX})
        insert(ps::Random::source(42, cell, face, step));
  }
  bool rejected = false;
  try {
    ps::Random::initial(42, std::uint64_t(1) << 32, 0);
  } catch (const std::out_of_range &) {
    rejected = true;
  }
  check(rejected, "Out-of-range cell ID aliases a stream");
  std::vector<ps::RandomState> reference(2048), parallel(reference.size());
  const auto work = [](std::uint64_t id) {
    auto rng = ps::Random::particle(42, id);
    for (std::uint64_t j = 0; j < 13 + id % 113; ++j)
      rng.bits();
    auto saved = rng.state();
    auto continued = ps::Random::restore_particle(id, saved);
    for (int j = 0; j < 11; ++j)
      continued.bits();
    return continued.state();
  };
  for (std::size_t i = 0; i < reference.size(); ++i)
    reference[i] = work(i);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 7)
#endif
  for (int i = 0; i < static_cast<int>(parallel.size()); ++i)
    parallel[i] = work(i);
  check(reference == parallel, "Worker scheduling changed particle random streams");
  check(ps::Random::particle(42, 1).state() != ps::Random::particle(43, 1).state(),
        "Seed has no effect");
}
} // namespace
int main() {
  try {
    static_assert(sizeof(ps::RandomState) == 16 &&
                  std::is_trivially_copyable<ps::RandomState>::value);
    reference_sequence();
    streams_and_parallel();
    check(ps::Random::uniform_from_bits(0) == 0x1p-53, "Uniform includes zero");
    check(ps::Random::uniform_from_bits(UINT64_MAX) == 1 - 0x1p-53, "Uniform includes one");
    ps::Random rng(123);
    for (int i = 0; i < 10000; ++i)
      check(ps::is_finite(rng.normal()), "Nonfinite Gaussian sample");
    std::cout << "PCG64 VERIFICATIONS PASSED emulated128="
#ifdef PCG_EMULATED_128BIT_MATH
              << 1
#else
              << 0
#endif
              << " particle_state_bytes=" << sizeof(ps::RandomState) << '\n';
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
