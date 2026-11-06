#pragma once
#include "mesh.hpp"
#include <functional>

namespace ps {
class Field {
public:
  const Mesh &mesh;
  Mat stiffness = nullptr, system = nullptr;
  Vec load = nullptr, rhs = nullptr, phi = nullptr, boundary_values = nullptr, lift = nullptr;
  Vec local_phi = nullptr;
  VecScatter scatter = nullptr;
  KSP ksp = nullptr;
  std::vector<V3> electric;
  std::vector<double> potential;
  std::vector<PetscInt> fixed;
  double eps_solid;
  PetscInt iterations = 0;
  double relative_residual = 0;
  Field(const Mesh &m, double eps = 4, const std::function<double(const Node &)> &bc = {});
  ~Field();
  Field(const Field &) = delete;
  Field &operator=(const Field &) = delete;
  double epsilon(const Cell &c) const { return c.material == 2 ? eps_solid : 1.; }
  void clear_load();
  void add(const Cell &c, const std::array<double, 4> &q);
  void assemble_load();
  void solve();
  // Rebind the local gather after repartition, retaining matrix, KSP and global phi.
  void refresh_mesh();
  void gather();
  double energy() const;
  double load_sum() const;
};
} // namespace ps
