#pragma once
#include "mesh.hpp"
#include <memory>

namespace ps {
struct ExteriorKernel;
// Boundary-integral exterior: dense reference or distributed matrix-free ring.
class Exterior {
  Mat coupling = nullptr, trace = nullptr, single_layer = nullptr, block = nullptr;
  Vec flux = nullptr, zero = nullptr, solution = nullptr, right = nullptr;
  KSP solver = nullptr;
  std::unique_ptr<ExteriorKernel> kernel;

public:
  Exterior(const Mesh &, Mat stiffness, Vec phi, Vec load, int max_faces, bool matrix_free = false);
  ~Exterior();
  Exterior(const Exterior &) = delete;
  Exterior &operator=(const Exterior &) = delete;
  void solve(PetscInt &iterations, double &relative_residual);
  double energy(Vec phi) const;
};
} // namespace ps
