#include "plasmasim/numeric.hpp"
#include <iostream>

int main() {
  volatile double nan = std::numeric_limits<double>::quiet_NaN();
  volatile double inf = std::numeric_limits<double>::infinity();
  if (ps::is_finite(nan) || ps::is_finite(inf) || ps::is_finite(-inf) || !ps::is_finite(1) ||
      !ps::is_finite(0) || ps::is_finite(ps::finite_max(0, nan))) {
    std::cerr << "Bit-pattern finite guards failed under fast math\n";
    return 1;
  }
  std::cout << "PASS bit-pattern finite guards under fast math\n";
}
