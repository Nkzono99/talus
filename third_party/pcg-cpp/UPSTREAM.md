# PCG C++ upstream source

- Repository: https://github.com/imneme/pcg-cpp
- Pinned commit: `428802d1a5634f96bcd0705fab379ff0113bcf13` (2022-04-08).
- Retrieved 2026-11-07 from the upstream GitHub API; headers and upstream tests are unmodified.
- License: Apache-2.0 OR MIT, at the recipient's option. Both license texts and
  upstream copyright notices are included.
- Official documentation: https://www.pcg-random.org/using-pcg-cpp.html

The three headers provide the upstream `pcg64` alias (PCG XSL RR 128/64,
settable stream). No C/Fortran binding is required. Vendoring keeps the HPC
build independent of network access; updating requires deliberately changing
this pin and rerunning the known-answer/state/restart tests.

`test-high/check-pcg64.cpp`, `test-high/pcg-test.cpp` and its expected output
are retained as an upstream regression fixture. Our thin binary-state adapter
is in `include/plasmasim/random.hpp`, outside the vendored library. It accesses
the protected upstream state solely for portable two-word serialization;
the recurrence, output permutation and seeding use the upstream implementation.
