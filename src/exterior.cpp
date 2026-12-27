#include "talus/options.hpp"
#include "talus/exterior.hpp"
#include "talus/field.hpp"
#include "talus/distributed.hpp"
#include "talus/parallel.hpp"
#include "talus/surface.hpp"
#include <algorithm>
#include <numeric>

namespace ps {
namespace {
struct Triangle {
  std::array<PetscInt, 3> gid;
  std::array<V3, 3> x;
  V3 normal, center;
  double area;
};
// Gauss-Legendre on [0,1]; Duffy coordinates handle the weak self singularity.
std::vector<std::array<double, 2>> gauss(int n) {
  std::vector<std::array<double, 2>> rule(n);
  for (int i = 0; i < n; ++i) {
    double x = std::cos(pi * (i + .75) / (n + .5)), derivative = 0;
    for (int iteration = 0; iteration < 30; ++iteration) {
      double p = 1, prev = 0;
      for (int k = 1; k <= n; ++k) {
        double old = p;
        p = ((2 * k - 1) * x * p - (k - 1) * prev) / k;
        prev = old;
      }
      derivative = n * (x * p - prev) / (x * x - 1);
      const double change = p / derivative;
      x -= change;
      if (std::abs(change) < 2e-15)
        break;
    }
    rule[i] = {(1 + x) / 2, 1 / ((1 - x * x) * derivative * derivative)};
  }
  return rule;
}
std::array<double, 4> kernels(const V3 &target, const Triangle &source, bool self,
                              const std::vector<std::array<double, 2>> &rule) {
  std::array<double, 4> value{}; // V(P0), K(P1_0), K(P1_1), K(P1_2)
  if (self) {
    for (int edge = 0; edge < 3; ++edge) {
      const auto a = source.x[edge] - target, b = source.x[(edge + 1) % 3] - target;
      const double jac = norm(cross(a, b));
      for (const auto &q : rule)
        value[0] += q[1] * jac / (4 * pi * norm((1 - q[0]) * a + q[0] * b));
    }
  } else {
    for (const auto &u : rule)
      for (const auto &v : rule) {
        const std::array<double, 3> shape{1 - u[0], u[0] * (1 - v[0]), u[0] * v[0]};
        V3 x{};
        for (int i = 0; i < 3; ++i)
          x = x + shape[i] * source.x[i];
        const auto r = target - x;
        const double distance = norm(r);
        const double w = 2 * source.area * u[0] * u[1] * v[1] / (4 * pi * distance);
        value[0] += w;
        for (int i = 0; i < 3; ++i)
          value[i + 1] += w * dot(r, source.normal) / (distance * distance) * shape[i];
      }
  }
  return value;
}
} // namespace
struct ExteriorKernel {
  struct Packet {
    Triangle triangle;
    std::array<double, 3> phi;
    double flux;
  };
  MPI_Comm comm;
  int rank, size;
  Mat stiffness, coupling;
  Vec boundary_phi = nullptr, temporary = nullptr, phi_shape, flux_shape;
  VecScatter scatter = nullptr;
  std::vector<Triangle> local;
  std::vector<int> counts, first;
  std::vector<std::array<double, 2>> rule = gauss(12);
  ExteriorKernel(const Mesh &m, Mat k, Mat b, Vec phi, Vec flux, std::vector<Triangle> triangles,
                 std::vector<int> sizes)
      : comm(m.comm), rank(m.rank), size(m.size), stiffness(k), coupling(b), phi_shape(phi),
        flux_shape(flux), local(std::move(triangles)), counts(std::move(sizes)), first(size) {
    for (int r = 1; r < size; ++r)
      first[r] = first[r - 1] + counts[r - 1];
    std::vector<PetscInt> ids;
    ids.reserve(3 * local.size());
    for (const auto &t : local)
      for (auto gid : t.gid)
        ids.push_back(gid);
    IS from, to;
    PS_PETSC(ISCreateGeneral(PETSC_COMM_SELF, ids.size(), ids.data(), PETSC_COPY_VALUES, &from));
    PS_PETSC(ISCreateStride(PETSC_COMM_SELF, ids.size(), 0, 1, &to));
    PS_PETSC(VecCreateSeq(PETSC_COMM_SELF, ids.size(), &boundary_phi));
    PS_PETSC(VecScatterCreate(phi, from, boundary_phi, to, &scatter));
    PS_PETSC(ISDestroy(&from));
    PS_PETSC(ISDestroy(&to));
    PS_PETSC(VecDuplicate(phi, &temporary));
  }
  ~ExteriorKernel() {
    VecScatterDestroy(&scatter);
    VecDestroy(&boundary_phi);
    VecDestroy(&temporary);
  }
  void multiply(Vec x, Vec y) {
    Vec xp, xt, yp, yt;
    PS_PETSC(VecNestGetSubVec(x, 0, &xp));
    PS_PETSC(VecNestGetSubVec(x, 1, &xt));
    PS_PETSC(VecNestGetSubVec(y, 0, &yp));
    PS_PETSC(VecNestGetSubVec(y, 1, &yt));
    PS_PETSC(MatMult(stiffness, xp, yp));
    PS_PETSC(MatMult(coupling, xt, temporary));
    PS_PETSC(VecAXPY(yp, 1, temporary));
    PS_PETSC(VecScatterBegin(scatter, xp, boundary_phi, INSERT_VALUES, SCATTER_FORWARD));
    PS_PETSC(VecScatterEnd(scatter, xp, boundary_phi, INSERT_VALUES, SCATTER_FORWARD));
    const PetscScalar *p, *t;
    PetscScalar *out;
    PS_PETSC(VecGetArrayRead(boundary_phi, &p));
    PS_PETSC(VecGetArrayRead(xt, &t));
    PS_PETSC(VecGetArray(yt, &out));
    std::vector<Packet> source(local.size()), incoming;
    for (std::size_t i = 0; i < local.size(); ++i) {
      source[i] = {local[i], {p[3 * i], p[3 * i + 1], p[3 * i + 2]}, t[i]};
      out[i] = (p[3 * i] + p[3 * i + 1] + p[3 * i + 2]) / 6;
    }
    PS_PETSC(VecRestoreArrayRead(xt, &t));
    PS_PETSC(VecRestoreArrayRead(boundary_phi, &p));
    // Only one source rank's geometry/values is resident in each ring step.
    // O(N_boundary^2) quadrature work remains, without an O(N_boundary^2) matrix.
    for (int step = 0; step < size; ++step) {
      const int owner = (rank - step + size) % size;
      parallel_for(
          local.size(),
          [&](std::size_t i) {
            double value = 0;
            for (std::size_t j = 0; j < source.size(); ++j) {
              const auto &s = source[j];
              const auto k =
                  kernels(local[i].center, s.triangle, first[rank] + i == first[owner] + j, rule);
              value += k[0] * s.flux - k[1] * s.phi[0] - k[2] * s.phi[1] - k[3] * s.phi[2];
            }
            out[i] += value;
          },
          0);
      if (step + 1 < size) {
        incoming.resize(counts[(owner + size - 1) % size]);
        const MpiRecord<Packet> record;
        MPI_Sendrecv(source.data(), mpi_count(source.size()), record,
                     (rank + 1) % size, 431, incoming.data(),
                     mpi_count(incoming.size()), record,
                     (rank + size - 1) % size, 431, comm, MPI_STATUS_IGNORE);
        source.swap(incoming);
      }
    }
    PS_PETSC(VecRestoreArray(yt, &out));
  }
  static PetscErrorCode mult(Mat a, Vec x, Vec y) {
    ExteriorKernel *context = nullptr;
    PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(a, &context));
    try {
      context->multiply(x, y);
    } catch (const std::exception &e) {
      SETERRQ(PetscObjectComm((PetscObject)a), PETSC_ERR_LIB, "%s", e.what());
    }
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  static PetscErrorCode vectors(Mat a, Vec *right, Vec *left) {
    ExteriorKernel *context = nullptr;
    PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(a, &context));
    for (auto target : {right, left})
      if (target) {
        Vec parts[2];
        PetscCall(VecDuplicate(context->phi_shape, &parts[0]));
        PetscCall(VecDuplicate(context->flux_shape, &parts[1]));
        PetscCall(VecCreateNest(context->comm, 2, nullptr, parts, target));
        PetscCall(VecDestroy(&parts[0]));
        PetscCall(VecDestroy(&parts[1]));
      }
    PetscFunctionReturn(PETSC_SUCCESS);
  }
};
Exterior::Exterior(const Mesh &m, Mat stiffness, Vec phi, Vec load, int max_faces,
                   bool matrix_free, const std::vector<PetscInt> &fixed,
                   const std::function<PetscInt(PetscInt)> &dof, bool warm_start) {
  PetscInt owned_nodes, global_nodes;
  PS_PETSC(VecGetLocalSize(phi, &owned_nodes));
  PS_PETSC(VecGetSize(phi, &global_nodes));
  for (int periodic : m.options.periodic)
    require(!periodic, "Free-space Green function cannot be combined with periodic directions");
  std::vector<Triangle> local;
  for (const auto &c : m.cells)
    for (int face = 0; face < 4; ++face)
      if (c.neighbor_rank[face] < 0 && c.boundary[face] == 50) {
        Triangle t{};
        int j = 0;
        for (int i = 0; i < 4; ++i)
          if (i != face) {
            t.gid[j] = dof ? dof(c.gid[i]) : c.gid[i];
            t.x[j++] = c.x[i];
            t.center = t.center + (1. / 3) * c.x[i];
          }
        t.area = c.area(face);
        t.normal = c.outward(face);
        local.push_back(t);
        faces.push_back(surface_key(c, face));
      }
  const int count = mpi_count(local.size());
  std::vector<int> counts(m.size), offsets(m.size);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, m.comm);
  int total = 0, first = 0;
  for (int r = 0; r < m.size; ++r) {
    if (r == m.rank)
      first = total;
    if (!matrix_free)
      offsets[r] = total;
    require(counts[r] <= std::numeric_limits<int>::max() - total,
            "Exterior face count exceeds MPI/PETSc index range");
    total += counts[r];
  }
  require(total > 0 && (matrix_free || total <= max_faces),
          "Dense free-space reference exceeds -bem_max_faces; coarsen exterior mesh or explicitly "
          "increase the limit");
  // FEM: K phi - integral_Gamma(N_i t) = load.
  std::vector<PetscInt> row, col;
  std::vector<double> data;
  for (int j = 0; j < count; ++j)
    for (int i = 0; i < 3; ++i) {
      row.push_back(local[j].gid[i]);
      col.push_back(first + j);
      data.push_back(-local[j].area / 3);
    }
  PS_PETSC(MatCreate(m.comm, &coupling));
  PS_PETSC(MatSetSizes(coupling, owned_nodes, count, global_nodes, total));
  PS_PETSC(MatSetType(coupling, MATAIJ));
  PS_PETSC(MatSetPreallocationCOO(coupling, row.size(), row.data(), col.data()));
  PS_PETSC(MatSetValuesCOO(coupling, data.data(), ADD_VALUES));
  PS_PETSC(MatZeroRows(coupling, fixed.size(), fixed.data(), 0., nullptr, nullptr));
  PS_PETSC(VecCreateMPI(m.comm, count, total, &flux));
  PS_PETSC(VecDuplicate(flux, &external_trace));
  if (matrix_free) {
    require(global_nodes <= std::numeric_limits<PetscInt>::max() - total,
            "Exterior block exceeds PETSc index range");
    kernel = std::make_unique<ExteriorKernel>(m, stiffness, coupling, phi, flux, std::move(local),
                                              counts);
    PS_PETSC(MatCreateShell(m.comm, owned_nodes + count, owned_nodes + count,
                            global_nodes + total, global_nodes + total, kernel.get(), &block));
    PS_PETSC(MatShellSetOperation(block, MATOP_MULT,
                                  reinterpret_cast<void (*)(void)>(ExteriorKernel::mult)));
    PS_PETSC(MatShellSetOperation(block, MATOP_CREATE_VECS,
                                  reinterpret_cast<void (*)(void)>(ExteriorKernel::vectors)));
  } else {
    std::vector<Triangle> triangles(total);
    const MpiRecord<Triangle> record;
    MPI_Allgatherv(local.data(), count, record,
                   triangles.data(), counts.data(), offsets.data(), record, m.comm);
    row.clear();
    col.clear();
    data.clear();
    row.reserve(static_cast<std::size_t>(count) * 3 * total);
    col.reserve(row.capacity());
    data.reserve(row.capacity());
    PS_PETSC(MatCreateDense(m.comm, count, count, total, total, nullptr, &single_layer));
    std::vector<PetscInt> all_columns(total);
    std::iota(all_columns.begin(), all_columns.end(), 0);
    const auto rule = gauss(12);
    for (int i = 0; i < count; ++i) {
      const PetscInt global = first + i;
      std::vector<double> values(total);
      for (int j = 0; j < total; ++j) {
        const auto kernel = kernels(local[i].center, triangles[j], global == j, rule);
        values[j] = kernel[0];
        for (int k = 0; k < 3; ++k) {
          row.push_back(global);
          col.push_back(triangles[j].gid[k]);
          data.push_back((global == j ? 1. / 6 : 0) - kernel[k + 1]);
        }
      }
      PS_PETSC(MatSetValues(single_layer, 1, &global, total, all_columns.data(), values.data(),
                            INSERT_VALUES));
    }
    PS_PETSC(MatAssemblyBegin(single_layer, MAT_FINAL_ASSEMBLY));
    PS_PETSC(MatAssemblyEnd(single_layer, MAT_FINAL_ASSEMBLY));
    // Exterior trace: (1/2 - K_BEM) phi + V t = 0, phi(infinity)=0, without the external part of phi.
    PS_PETSC(MatCreate(m.comm, &trace));
    PS_PETSC(MatSetSizes(trace, count, owned_nodes, total, global_nodes));
    PS_PETSC(MatSetType(trace, MATAIJ));
    PS_PETSC(MatSetPreallocationCOO(trace, row.size(), row.data(), col.data()));
    PS_PETSC(MatSetValuesCOO(trace, data.data(), ADD_VALUES));
    Mat blocks[4] = {stiffness, coupling, trace, single_layer};
    PS_PETSC(MatCreateNest(m.comm, 2, nullptr, 2, nullptr, blocks, &block));
    PS_PETSC(MatNestSetVecType(block, VECNEST));
  }
  PS_PETSC(VecSet(flux, 0));
  PS_PETSC(VecSet(external_trace, 0));
  Vec solutions[2] = {phi, flux}, loads[2] = {load, external_trace};
  PS_PETSC(VecCreateNest(m.comm, 2, nullptr, solutions, &solution));
  PS_PETSC(VecCreateNest(m.comm, 2, nullptr, loads, &right));
  PS_PETSC(KSPCreate(m.comm, &solver));
  PS_PETSC(KSPSetOptionsPrefix(solver, "exterior_"));
  PS_PETSC(KSPSetOperators(solver, block, block));
  PS_PETSC(KSPSetType(solver, KSPGMRES));
  PS_PETSC(KSPGMRESSetRestart(solver, 200));
  PS_PETSC(KSPSetTolerances(solver, 1e-10, 1e-13, PETSC_DEFAULT, 4000));
  PC pc;
  PS_PETSC(KSPGetPC(solver, &pc));
  PS_PETSC(PCSetType(pc, PCNONE));
  PS_PETSC(KSPSetFromOptions(solver));
  configure_initial_guess(solver, warm_start);
  record_solver_options(solver);
  PS_PETSC(KSPSetErrorIfNotConverged(solver, PETSC_TRUE));
}
Exterior::~Exterior() {
  KSPDestroy(&solver);
  VecDestroy(&solution);
  VecDestroy(&right);
  VecDestroy(&flux);
  VecDestroy(&external_potential);
  VecDestroy(&external_trace);
  MatDestroy(&block);
  MatDestroy(&coupling);
  MatDestroy(&trace);
  MatDestroy(&single_layer);
}
void Exterior::setup_solver() {
  PS_PETSC(KSPSetUp(solver));
}
void Exterior::solve(PetscInt &iterations, double &relative_residual) {
  // Updating a VecNest child does not invalidate the parent's cached norm.
  // Assemble the parent through the public API before KSP computes ||b||.
  PS_PETSC(VecAssemblyBegin(right));
  PS_PETSC(VecAssemblyEnd(right));
  PS_PETSC(KSPSolve(solver, right, solution));
  PS_PETSC(KSPGetIterationNumber(solver, &iterations));
  Vec residual;
  PS_PETSC(VecDuplicate(right, &residual));
  PS_PETSC(MatMult(block, solution, residual));
  PS_PETSC(VecAXPY(residual, -1, right));
  PS_PETSC(VecAssemblyBegin(residual));
  PS_PETSC(VecAssemblyEnd(residual));
  double nr, nb;
  PS_PETSC(VecNorm(residual, NORM_2, &nr));
  PS_PETSC(VecNorm(right, NORM_2, &nb));
  relative_residual = nr / std::max(nb, 1e-30);
  PS_PETSC(VecDestroy(&residual));
  require(is_finite(nr) && is_finite(nb) && is_finite(relative_residual),
          "Nonfinite exterior Poisson residual");
}
std::map<std::uint64_t, double> Exterior::solution_flux() const {
  struct Entry { std::uint64_t face; double value; };
  std::vector<Entry> local(faces.size());
  const PetscScalar *values;
  PS_PETSC(VecGetArrayRead(flux, &values));
  for (std::size_t i = 0; i < faces.size(); ++i) local[i] = {faces[i], values[i]};
  PS_PETSC(VecRestoreArrayRead(flux, &values));
  MPI_Comm comm;
  PS_PETSC(PetscObjectGetComm(reinterpret_cast<PetscObject>(flux), &comm));
  std::map<std::uint64_t, double> all;
  for (const auto &entry : allgather_records(local, comm)) all.emplace(entry.face, entry.value);
  return all;
}
void Exterior::restore_flux(const std::map<std::uint64_t, double> &saved) {
  PetscScalar *values;
  PS_PETSC(VecGetArray(flux, &values));
  for (std::size_t i = 0; i < faces.size(); ++i) values[i] = saved.at(faces[i]);
  PS_PETSC(VecRestoreArray(flux, &values));
}
void Exterior::set_external_potential(Vec given) {
  if (!external_potential) PS_PETSC(VecDuplicate(given, &external_potential));
  PS_PETSC(VecCopy(given, external_potential));
  Vec none, rows, parts[2], results[2], from, to;
  PS_PETSC(VecDuplicate(flux, &none));
  PS_PETSC(VecSet(none, 0));
  PS_PETSC(VecDuplicate(given, &rows));
  parts[0] = external_potential, parts[1] = none;
  results[0] = rows, results[1] = external_trace;
  MPI_Comm comm;
  PS_PETSC(PetscObjectGetComm(reinterpret_cast<PetscObject>(flux), &comm));
  PS_PETSC(VecCreateNest(comm, 2, nullptr, parts, &from));
  PS_PETSC(VecCreateNest(comm, 2, nullptr, results, &to));
  PS_PETSC(MatMult(block, from, to));
  for (auto *vector : {&from, &to, &rows, &none}) PS_PETSC(VecDestroy(vector));
}
double Exterior::energy(Vec phi) const {
  Vec boundary;
  PS_PETSC(VecDuplicate(phi, &boundary));
  PS_PETSC(MatMult(coupling, flux, boundary));
  double energy, external = 0;
  PS_PETSC(VecDot(phi, boundary, &energy));
  if (external_potential) PS_PETSC(VecDot(external_potential, boundary, &external));
  energy -= external;
  PS_PETSC(VecDestroy(&boundary));
  return .5 * energy;
}
} // namespace ps
