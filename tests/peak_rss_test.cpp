#include "talus/parallel.hpp"
#include <iostream>
#include <memory>

int main() {
  const double before = ps::peak_rss_bytes();
  constexpr std::size_t bytes = 64 * 1024 * 1024;
  auto memory = std::make_unique<unsigned char[]>(bytes);
  volatile unsigned char *touch = memory.get();
  for (std::size_t i = 0; i < bytes; i += 4096) touch[i] = 1;
  const double after = ps::peak_rss_bytes();
  memory.reset();
  const double released = ps::peak_rss_bytes();
  // Linux 6.2 and later batch the RSS counters per CPU, so two readings of the same
  // high-water mark can differ by some pages. Losing the mark would cost all of `bytes`.
  constexpr double slack = 4 * 1024 * 1024;
  const bool ok = before > 0 && after >= bytes && released >= after - slack;
  std::cout << (ok ? "PASS" : "FAIL") << " peak_rss before=" << before << " touched=" << after
            << " released=" << released << std::endl;
  ps::require(ok, "Peak RSS must count touched memory and retain the high-water mark");
}
