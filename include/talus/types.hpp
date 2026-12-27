#pragma once
#include "numeric.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <petscksp.h>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(PETSC_USE_COMPLEX) || !defined(PETSC_USE_REAL_DOUBLE)
#error "talus requires real, double precision PETSc"
#endif

// Ends the whole job, also the programs that receive data ([export]).
#define PS_PETSC(expr) PetscCallAbort(MPI_COMM_WORLD, (expr))
namespace ps {
using V3 = std::array<double, 3>;
inline V3 operator+(const V3 &a, const V3 &b) {
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline V3 operator-(const V3 &a, const V3 &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline V3 operator*(double a, const V3 &b) {
  return {a * b[0], a * b[1], a * b[2]};
}
inline double dot(const V3 &a, const V3 &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline V3 cross(const V3 &a, const V3 &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline double norm(const V3 &a) {
  return std::sqrt(dot(a, a));
}
inline void require(bool condition, const std::string &message) {
  if (!condition)
    throw std::runtime_error(message);
}
// Literal diagnostics must not allocate a std::string on successful hot paths.
inline void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
inline int mpi_count(std::size_t n) {
  require(n <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
          "MPI record/index count exceeds INT_MAX");
  return static_cast<int>(n);
}
inline double global_sum(double x, MPI_Comm comm) {
  double y;
  MPI_Allreduce(&x, &y, 1, MPI_DOUBLE, MPI_SUM, comm);
  return y;
}
inline double global_max(double x, MPI_Comm comm) {
  double y;
  MPI_Allreduce(&x, &y, 1, MPI_DOUBLE, MPI_MAX, comm);
  return y;
}
constexpr double pi = 3.14159265358979323846;
} // namespace ps
