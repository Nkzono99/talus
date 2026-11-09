#include "plasmasim/field.hpp"
#include "plasmasim/exterior.hpp"
#include "plasmasim/parallel.hpp"
#include <algorithm>

namespace ps {
Field::Field(const Mesh &m, double eps, const std::function<double(const Node &)> &bc,
             FieldOptions opts)
    : mesh(m), eps_solid(eps), options(opts) {
  require(is_finite(eps) && eps > 0, "Dielectric relative permittivity must be positive");
  PS_PETSC(MatCreate(mesh.comm, &stiffness));
  PS_PETSC(MatSetSizes(stiffness, mesh.owned_nodes, mesh.owned_nodes, mesh.global_nodes,
                       mesh.global_nodes));
  PS_PETSC(MatSetType(stiffness, MATAIJ));
  std::vector<PetscInt> rows(16 * mesh.cells.size()), cols(rows.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) {
        rows[16 * ci + 4 * i + j] = c.gid[i];
        cols[16 * ci + 4 * i + j] = c.gid[j];
      }
  });
  PS_PETSC(MatSetPreallocationCOO(stiffness, static_cast<PetscCount>(rows.size()), rows.data(),
                                  cols.data()));
  std::vector<PetscInt>().swap(rows);
  std::vector<PetscInt>().swap(cols);
  std::vector<PetscScalar> values(16 * mesh.cells.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        values[16 * ci + 4 * i + j] = epsilon(c) * c.volume * dot(c.grad[i], c.grad[j]);
  });
  PS_PETSC(MatSetValuesCOO(stiffness, values.data(), ADD_VALUES));
  std::vector<PetscScalar>().swap(values);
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
  for (const auto &node : mesh.field_nodes) {
    if (node.gid < start || node.gid >= end)
      continue;
    for (double x : node.x)
      coordinates.push_back(x);
    if (node.boundary == 10 || node.boundary == 11) {
      const double value = bc ? bc(node) : 0.;
      require(is_finite(value), "Nonfinite Dirichlet potential");
      fixed.push_back(node.gid);
      PS_PETSC(VecSetValue(boundary_values, node.gid, value, INSERT_VALUES));
    }
  }
  require(coordinates.size() == static_cast<std::size_t>(3 * mesh.owned_nodes),
          "Invalid node ownership");
  PS_PETSC(VecAssemblyBegin(boundary_values));
  PS_PETSC(VecAssemblyEnd(boundary_values));
  PS_PETSC(MatMult(stiffness, boundary_values, lift));
  if (options.free_space) {
    require(!options.neutralizing_background,
            "Free-space Poisson needs no neutralizing background");
    PS_PETSC(MatZeroRowsColumns(stiffness, fixed.size(), fixed.data(), 1., nullptr, nullptr));
    exterior = std::make_unique<Exterior>(mesh, stiffness, phi, rhs, options.bem_max_faces,
                                          options.bem_matrix_free, fixed);
    refresh_mesh();
    clear_load();
    return;
  }
  // The uneliminated matrix is needed only for the already-computed lift.
  // Keep one sparse volume matrix throughout the ordinary Poisson solve.
  system = stiffness;
  stiffness = nullptr;
  PS_PETSC(MatZeroRowsColumns(system, static_cast<PetscInt>(fixed.size()), fixed.data(), 1.,
                              nullptr, nullptr));
  singular = global_sum(static_cast<double>(fixed.size()), mesh.comm) == 0;
  PS_PETSC(MatSetOption(system, MAT_SPD, singular ? PETSC_FALSE : PETSC_TRUE));
  if (singular) {
    PS_PETSC(MatNullSpaceCreate(mesh.comm, PETSC_TRUE, 0, nullptr, &nullspace));
    PS_PETSC(MatSetNullSpace(system, nullspace));
    PS_PETSC(MatSetTransposeNullSpace(system, nullspace));
    PS_PETSC(VecDuplicate(phi, &volume_weights));
    PS_PETSC(VecSet(volume_weights, 0));
    for (const auto &c : mesh.cells) {
      std::array<double, 4> w;
      w.fill(c.volume / 4);
      PS_PETSC(VecSetValues(volume_weights, 4, c.gid.data(), w.data(), ADD_VALUES));
    }
    PS_PETSC(VecAssemblyBegin(volume_weights));
    PS_PETSC(VecAssemblyEnd(volume_weights));
  }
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
  exterior.reset();
  VecScatterDestroy(&scatter);
  VecDestroy(&local_phi);
  KSPDestroy(&ksp);
  VecDestroy(&load);
  VecDestroy(&rhs);
  VecDestroy(&phi);
  VecDestroy(&boundary_values);
  VecDestroy(&lift);
  VecDestroy(&volume_weights);
  MatNullSpaceDestroy(&nullspace);
  MatDestroy(&system);
  MatDestroy(&stiffness);
}
void Field::clear_load() {
  PS_PETSC(VecSet(load, 0));
  plasma_load.assign(mesh.cells.size(), {});
}
void Field::add(const Cell &c, const std::array<double, 4> &q, bool volume) {
  PS_PETSC(VecSetValues(load, 4, c.gid.data(), q.data(), ADD_VALUES));
  if (volume && c.material == 1)
    for (int i = 0; i < 4; ++i)
      plasma_load.at(c.order - mesh.cell_offsets[mesh.rank])[i] += q[i];
}
void Field::assemble_load() {
  PS_PETSC(VecAssemblyBegin(load));
  PS_PETSC(VecAssemblyEnd(load));
}
void Field::setup_solver() {
  if (exterior)
    exterior->setup_solver();
  else
    PS_PETSC(KSPSetUp(ksp));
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
  if (exterior) {
    exterior->solve(iterations, relative_residual);
    gather();
    return;
  }
  neutralizing_charge = 0;
  if (singular) {
    PetscScalar q, volume;
    PetscReal magnitude;
    PS_PETSC(VecSum(rhs, &q));
    PS_PETSC(VecNorm(rhs, NORM_1, &magnitude));
    if (options.neutralizing_background) {
      PS_PETSC(VecSum(volume_weights, &volume));
      neutralizing_charge = -q;
      PS_PETSC(VecAXPY(rhs, -q / volume, volume_weights));
    } else
      require(std::abs(q) < 1e-11 * std::max(1., magnitude),
              "Periodic/pure Neumann Poisson requires net zero charge; explicitly enable "
              "-neutralizing_background to add uniform compensating charge");
    PS_PETSC(MatNullSpaceRemove(nullspace, rhs));
  }
  PS_PETSC(KSPSolve(ksp, rhs, phi));
  if (singular)
    PS_PETSC(MatNullSpaceRemove(nullspace, phi));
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
  require(is_finite(nr) && is_finite(nb) && is_finite(relative_residual),
          "Nonfinite Poisson residual");
  gather();
}
void Field::gather() {
  PS_PETSC(VecScatterBegin(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  const PetscScalar *a;
  PS_PETSC(VecGetArrayRead(local_phi, &a));
  std::copy(a, a + potential.size(), potential.begin());
  PS_PETSC(VecRestoreArrayRead(local_phi, &a));
  parallel_for(mesh.cells.size(), [&](std::size_t c) {
    electric[c] = {0, 0, 0};
    const auto &cell = mesh.cells[c];
    for (int i = 0; i < 4; ++i)
      electric[c] = electric[c] - potential[cell.node[i]] * cell.grad[i];
  });
}
double Field::energy() const {
  double u = 0;
  for (std::size_t i = 0; i < mesh.cells.size(); ++i)
    u += .5 * epsilon(mesh.cells[i]) * mesh.cells[i].volume * dot(electric[i], electric[i]);
  return global_sum(u, mesh.comm) + (exterior ? exterior->energy(phi) : 0);
}
double Field::load_sum() const {
  PetscScalar q;
  PS_PETSC(VecSum(load, &q));
  return q;
}
} // namespace ps
