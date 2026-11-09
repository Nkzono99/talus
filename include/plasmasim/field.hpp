#pragma once
#include "mesh.hpp"
#include <functional>
#include <memory>

namespace ps {
struct FieldOptions {
  bool neutralizing_background = false;
  bool free_space = false;
  int bem_max_faces = 8192;
  bool bem_matrix_free = false;
};
class Exterior;
class Field {
public:
  const Mesh &mesh;
  Mat stiffness = nullptr, system = nullptr;
  Vec load = nullptr, rhs = nullptr, phi = nullptr, boundary_values = nullptr, lift = nullptr;
  Vec local_phi = nullptr;
  Vec volume_weights = nullptr;
  MatNullSpace nullspace = nullptr;
  VecScatter scatter = nullptr;
  KSP ksp = nullptr;
  std::unique_ptr<Exterior> exterior;
  std::vector<V3> electric;
  std::vector<double> potential;
  // Element volume RHS, before surface-sheet loads. Used only by diagnostics.
  std::vector<std::array<double, 4>> plasma_load;
  std::vector<PetscInt> fixed;
  double eps_solid;
  FieldOptions options;
  bool singular = false;
  double neutralizing_charge = 0;
  PetscInt iterations = 0;
  double relative_residual = 0;
  Field(const Mesh &m, double eps = 4, const std::function<double(const Node &)> &bc = {},
        FieldOptions options = {});
  ~Field();
  Field(const Field &) = delete;
  Field &operator=(const Field &) = delete;
  double epsilon(const Cell &c) const { return c.material == 2 ? eps_solid : 1.; }
  void clear_load();
  // Set volume=false for a prescribed surface sheet (not part of plasma RHS).
  void add(const Cell &c, const std::array<double, 4> &q, bool volume = true);
  void assemble_load();
  void setup_solver();
  void solve();
  // Rebind the local gather after repartition, retaining matrix, KSP and global phi.
  void refresh_mesh();
  void gather();
  double energy() const;
  double load_sum() const;
};
} // namespace ps
