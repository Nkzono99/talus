#pragma once
#include "types.hpp"
#include <exception>
#include <sys/resource.h>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ps {
inline int thread_count() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}
// MPI, PETSc and HDF5 calls stay on the initial thread. Worker failures are
// rethrown there instead of escaping an OpenMP region (which would terminate).
template <class Function>
void parallel_for(std::size_t count, Function function, std::size_t threshold = 128) {
  require(count <= static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()),
          "Parallel loop exceeds index range");
  std::exception_ptr failure;
#ifndef _OPENMP
  (void)threshold;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count > threshold && thread_count() > 1)
#endif
  for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(count); ++i) {
    try {
      function(static_cast<std::size_t>(i));
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical(plasmasim_parallel_failure)
#endif
      {
        if (!failure)
          failure = std::current_exception();
      }
    }
  }
  if (failure)
    std::rethrow_exception(failure);
}
struct MpiRuntime {
  int provided = 0;
  MpiRuntime(int &argc, char **&argv) {
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    if (provided < MPI_THREAD_FUNNELED)
      MPI_Abort(MPI_COMM_WORLD, 1);
  }
  ~MpiRuntime() { MPI_Finalize(); }
  MpiRuntime(const MpiRuntime &) = delete;
  MpiRuntime &operator=(const MpiRuntime &) = delete;
};
inline double peak_rss_bytes() {
  rusage usage{};
  require(getrusage(RUSAGE_SELF, &usage) == 0, "Cannot read process peak RSS");
  return 1024. * usage.ru_maxrss; // Linux/KUDPC: ru_maxrss is in KiB.
}
} // namespace ps
