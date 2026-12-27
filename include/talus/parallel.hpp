#pragma once
#include "types.hpp"
#include <chrono>
#include <exception>
#include <fstream>
#include <signal.h>
#include <sstream>
#include <sys/resource.h>
#include <system_error>
#include <thread>
#include <utility>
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
// Since some moment in the past. Any thread may ask, other than for MPI_Wtime.
inline double clock_seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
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
#pragma omp critical(talus_parallel_failure)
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
// Starts a thread beside those of the simulation, which keep the signals to themselves. The result is
// empty if the system has no thread left.
template <class Function> std::thread background_thread(Function function) {
  std::thread thread;
  sigset_t all, previous;
  sigfillset(&all);
  pthread_sigmask(SIG_SETMASK, &all, &previous);
  try {
    thread = std::thread(std::move(function));
  } catch (const std::system_error &) {
  }
  pthread_sigmask(SIG_SETMASK, &previous, nullptr);
  return thread;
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
#ifdef __linux__
  // icpx 2023.2 can eliminate the getrusage output at -O2/-O3. Linux reports
  // the same resident high-water mark in KiB through this procfs entry.
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line))
    if (line.compare(0, 6, "VmHWM:") == 0) {
      std::istringstream value(line.substr(6));
      double kib = 0;
      std::string unit;
      require(bool(value >> kib >> unit) && kib > 0 && unit == "kB",
              "Cannot read process peak RSS");
      return 1024. * kib;
    }
  throw std::runtime_error("Cannot read process peak RSS");
#else
  rusage usage{};
  require(getrusage(RUSAGE_SELF, &usage) == 0, "Cannot read process peak RSS");
  return 1024. * usage.ru_maxrss; // Linux/KUDPC: ru_maxrss is in KiB.
#endif
}
} // namespace ps
