#include "plasmasim/field.hpp"
#include <algorithm>

namespace ps {
Field::Field(const Mesh &m, double eps, const std::function<double(const Node &)> &bc)
    : mesh(m), eps_solid(eps) {
  require(std::isfinite(eps) && eps > 0, "Dielectric relative permittivity must be positive");
  PS_PETSC(MatCreate(mesh.comm, &stiffness));
  PS_PETSC(MatSetSizes(stiffness, mesh.owned_nodes, mesh.owned_nodes, mesh.global_nodes,
                       mesh.global_nodes));
  PS_PETSC(MatSetType(stiffness, MATAIJ));
  std::vector<PetscInt> rows, cols;
  std::vector<PetscScalar> values;
  rows.reserve(16 * mesh.cells.size());
  cols.reserve(rows.capacity());
  values.reserve(rows.capacity());
  for (const auto &c : mesh.cells)
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) {
        rows.push_back(c.gid[i]);
        cols.push_back(c.gid[j]);
        values.push_back(epsilon(c) * c.volume * dot(c.grad[i], c.grad[j]));
      }
  PS_PETSC(MatSetPreallocationCOO(stiffness, static_cast<PetscCount>(rows.size()), rows.data(),
                                  cols.data()));
  PS_PETSC(MatSetValuesCOO(stiffness, values.data(), ADD_VALUES));
  PS_PETSC(MatSetOption(stiffness, MAT_SYMMETRIC, PETSC_TRUE));
  PS_PETSC(MatCreateVecs(stiffness, &phi, &load));
  PS_PETSC(VecDuplicate(phi, &rhs));
  PS_PETSC(VecDuplicate(phi, &boundary_values));
  PS_PETSC(VecDuplicate(phi, &lift));
  PS_PETSC(VecSet(phi, 0));
  PS_PETSC(VecSet(boundary_values, 0));
  PetscInt start, end;
  PS_PETSC(VecGetOwnershipRange(phi, &start, &end));
  std::vector<PetscReal> coordinates;
  for (const auto &node : mesh.nodes) {
    if (node.gid < start || node.gid >= end)
      continue;
    for (double x : node.x)
      coordinates.push_back(x);
    if (node.boundary == 10 || node.boundary == 11) {
      const double value = bc ? bc(node) : 0.;
      require(std::isfinite(value), "Nonfinite Dirichlet potential");
      fixed.push_back(node.gid);
      PS_PETSC(VecSetValue(boundary_values, node.gid, value, INSERT_VALUES));
    }
  }
  require(coordinates.size() == static_cast<std::size_t>(3 * mesh.owned_nodes),
          "Invalid node ownership");
  PS_PETSC(VecAssemblyBegin(boundary_values));
  PS_PETSC(VecAssemblyEnd(boundary_values));
  PS_PETSC(MatMult(stiffness, boundary_values, lift));
  PS_PETSC(MatDuplicate(stiffness, MAT_COPY_VALUES, &system));
  PS_PETSC(MatZeroRowsColumns(system, static_cast<PetscInt>(fixed.size()), fixed.data(), 1.,
                              nullptr, nullptr));
  PS_PETSC(MatSetOption(system, MAT_SPD, PETSC_TRUE));
  MatNullSpace near_null = nullptr;
  PS_PETSC(MatNullSpaceCreate(mesh.comm, PETSC_TRUE, 0, nullptr, &near_null));
  PS_PETSC(MatSetNearNullSpace(system, near_null));
  PS_PETSC(MatNullSpaceDestroy(&near_null));
  PS_PETSC(KSPCreate(mesh.comm, &ksp));
  PS_PETSC(KSPSetOperators(ksp, system, system));
  PS_PETSC(KSPSetType(ksp, KSPCG));
  PS_PETSC(KSPSetNormType(ksp, KSP_NORM_UNPRECONDITIONED));
  PS_PETSC(KSPSetTolerances(ksp, 1e-11, 1e-13, PETSC_DEFAULT, 2000));
  PC pc;
  PS_PETSC(KSPGetPC(ksp, &pc));
  PS_PETSC(PCSetType(pc, PCGAMG));
  PS_PETSC(PCSetCoordinates(pc, 3, mesh.owned_nodes, coordinates.data()));
  PS_PETSC(KSPSetFromOptions(ksp));
  PS_PETSC(KSPSetErrorIfNotConverged(ksp, PETSC_TRUE));
  refresh_mesh();
  clear_load();
}
void Field::refresh_mesh() {
  PS_PETSC(VecScatterDestroy(&scatter));
  PS_PETSC(VecDestroy(&local_phi));
  std::vector<PetscInt> local_ids;
  for (const auto &node : mesh.nodes)
    local_ids.push_back(node.gid);
  PS_PETSC(VecCreateSeq(PETSC_COMM_SELF, static_cast<PetscInt>(local_ids.size()), &local_phi));
  IS is;
  PS_PETSC(ISCreateGeneral(PETSC_COMM_SELF, static_cast<PetscInt>(local_ids.size()),
                           local_ids.data(), PETSC_COPY_VALUES, &is));
  PS_PETSC(VecScatterCreate(phi, is, local_phi, nullptr, &scatter));
  PS_PETSC(ISDestroy(&is));
  electric.resize(mesh.cells.size());
  potential.resize(mesh.nodes.size());
  gather();
}
Field::~Field() {
  VecScatterDestroy(&scatter);
  VecDestroy(&local_phi);
  KSPDestroy(&ksp);
  VecDestroy(&load);
  VecDestroy(&rhs);
  VecDestroy(&phi);
  VecDestroy(&boundary_values);
  VecDestroy(&lift);
  MatDestroy(&system);
  MatDestroy(&stiffness);
}
void Field::clear_load() {
  PS_PETSC(VecSet(load, 0));
}
void Field::add(const Cell &c, const std::array<double, 4> &q) {
  PS_PETSC(VecSetValues(load, 4, c.gid.data(), q.data(), ADD_VALUES));
}
void Field::assemble_load() {
  PS_PETSC(VecAssemblyBegin(load));
  PS_PETSC(VecAssemblyEnd(load));
}
void Field::solve() {
  PS_PETSC(VecWAXPY(rhs, -1., lift, load));
  if (!fixed.empty()) {
    std::vector<PetscScalar> vals(fixed.size());
    PS_PETSC(VecGetValues(boundary_values, static_cast<PetscInt>(fixed.size()), fixed.data(),
                          vals.data()));
    PS_PETSC(VecSetValues(rhs, static_cast<PetscInt>(fixed.size()), fixed.data(), vals.data(),
                          INSERT_VALUES));
  }
  PS_PETSC(VecAssemblyBegin(rhs));
  PS_PETSC(VecAssemblyEnd(rhs));
  PS_PETSC(KSPSolve(ksp, rhs, phi));
  PS_PETSC(KSPGetIterationNumber(ksp, &iterations));
  Vec residual;
  PS_PETSC(VecDuplicate(rhs, &residual));
  PS_PETSC(MatMult(system, phi, residual));
  PS_PETSC(VecAXPY(residual, -1., rhs));
  double nr, nb;
  PS_PETSC(VecNorm(residual, NORM_2, &nr));
  PS_PETSC(VecNorm(rhs, NORM_2, &nb));
  relative_residual = nr / std::max(nb, 1e-30);
  PS_PETSC(VecDestroy(&residual));
  require(std::isfinite(nr), "Nonfinite Poisson residual");
  gather();
}
void Field::gather() {
  PS_PETSC(VecScatterBegin(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  const PetscScalar *a;
  PS_PETSC(VecGetArrayRead(local_phi, &a));
  std::copy(a, a + potential.size(), potential.begin());
  PS_PETSC(VecRestoreArrayRead(local_phi, &a));
  for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
    electric[c] = {0, 0, 0};
    const auto &cell = mesh.cells[c];
    for (int i = 0; i < 4; ++i)
      electric[c] = electric[c] - potential[cell.node[i]] * cell.grad[i];
  }
}
double Field::energy() const {
  double u = 0;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    u += .5 * epsilon(mesh.cells[i]) * mesh.cells[i].volume * dot(electric[i], electric[i]);
  return global_sum(u, mesh.comm);
}
double Field::load_sum() const {
  PetscScalar q;
  PS_PETSC(VecSum(load, &q));
  return q;
}
} // namespace ps
