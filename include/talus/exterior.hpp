#pragma once
#include "mesh.hpp"
#include <memory>
#include <functional>
#include <map>
#include <vector>

namespace ps {
struct ExteriorKernel;
// Boundary-integral exterior: dense reference or distributed matrix-free ring.
class Exterior {
  Mat coupling = nullptr, trace = nullptr, single_layer = nullptr, block = nullptr;
  Vec flux = nullptr, zero = nullptr, solution = nullptr, right = nullptr;
  KSP solver = nullptr;
  std::unique_ptr<ExteriorKernel> kernel;
  std::vector<std::uint64_t> faces; // surface_key of each local entry of flux

public:
  Exterior(const Mesh &, Mat stiffness, Vec phi, Vec load, int max_faces, bool matrix_free = false,
           const std::vector<PetscInt> &fixed = {},
           const std::function<PetscInt(PetscInt)> &dof = {}, bool warm_start = false);
  ~Exterior();
  Exterior(const Exterior &) = delete;
  Exterior &operator=(const Exterior &) = delete;
  void solve(PetscInt &iterations, double &relative_residual);
  void setup_solver();
  double energy(Vec phi) const;
  // The normal derivative on every outer face, sorted by surface_key. With the potential it is the
  // whole solution: the energy needs it, and the next solve starts from it. Collective.
  std::map<std::uint64_t, double> solution_flux() const;
  void restore_flux(const std::map<std::uint64_t, double> &);
};
} // namespace ps
