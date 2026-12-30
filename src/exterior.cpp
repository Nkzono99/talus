#include "talus/options.hpp"
#include "talus/exterior.hpp"
#include "talus/field.hpp"
#include "talus/distributed.hpp"
#include "talus/parallel.hpp"
#include "talus/surface.hpp"
#include <algorithm>
#include <numeric>

namespace ps {
struct Exterior::Triangle {
  std::uint64_t key; // surface_key
  std::array<PetscInt, 3> gid;
  std::array<V3, 3> x;
  V3 normal, center;
  double area;
};
using Triangle = Exterior::Triangle;
namespace {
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
// Solves V X = T for the dense matrices of which each rank holds some rows, first[r] to first[r + 1]. rows: those of
// this rank one after the other, width entries each: V, then T, in whose place X is on return. V, the potential of
// charges on the triangles, is up to the areas of these close to a symmetric positive definite matrix. So the
// elimination looks for pivots only within blocks of rows of one rank. It also clears the rows above each block:
// all ranks have the same work to the end.
void eliminate(std::vector<double> &rows, int width, const std::vector<int> &first, int rank, MPI_Comm comm) {
  constexpr int most = 32, part = 512; // rows of a block, and columns of it that fit into the cache
  const auto stride = static_cast<std::size_t>(width);
  std::vector<double> block; // of the solved rows, from the column after them on
  for (int owner = 0; owner + 1 < static_cast<int>(first.size()); ++owner)
    for (int begin = first[owner]; begin < first[owner + 1]; begin += most) {
      const int end = std::min(begin + most, first[owner + 1]), size = end - begin, rest = width - end;
      const int own = owner == rank ? begin - first[rank] : -1; // the first row of the block, on its owner
      block.resize(static_cast<std::size_t>(size) * rest);
      if (own >= 0) {
        double *base = &rows[own * stride];
        for (int k = 0; k < size; ++k) {
          const int column = begin + k;
          int largest = k;
          for (int i = k + 1; i < size; ++i)
            if (std::abs(base[i * stride + column]) > std::abs(base[largest * stride + column])) largest = i;
          if (largest != k) std::swap_ranges(base + k * stride + column, base + (k + 1) * stride, base + largest * stride + column);
          double *row = base + k * stride;
          const double pivot = row[column];
          require(pivot != 0 && is_finite(pivot), "Singular free-space boundary matrix");
          for (int j = column + 1; j < width; ++j) row[j] /= pivot;
          for (int i = 0; i < size; ++i)
            if (i != k) subtract_multiples(base + i * stride + column, row + column + 1, stride, 1, base + i * stride + column + 1, width - column - 1);
        }
        for (int k = 0; k < size; ++k) std::copy_n(base + k * stride + end, rest, &block[static_cast<std::size_t>(k) * rest]);
      }
      MPI_Bcast(block.data(), mpi_count(block.size()), MPI_DOUBLE, owner, comm);
      for (int from = 0; from < rest; from += part)
        parallel_for(static_cast<std::size_t>(first[rank + 1] - first[rank]), [&](std::size_t i) {
          if (own >= 0 && static_cast<int>(i) >= own && static_cast<int>(i) < own + size) return;
          double *row = &rows[i * stride];
          subtract_multiples(row + begin, &block[from], rest, size, row + end + from, std::min(part, rest - from));
        });
    }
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
namespace {
// Runs a member function on the context of a matrix or a preconditioner, for PETSc.
template <class T, class Call> PetscErrorCode run(void *context, Call call) {
  PetscFunctionBeginUser;
  try {
    call(*static_cast<T *>(context));
  } catch (const std::exception &e) {
    SETERRQ(PETSC_COMM_SELF, PETSC_ERR_LIB, "%s", e.what());
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode condensed_product(Mat a, Vec x, Vec y) {
  void *context;
  PetscFunctionBeginUser;
  PetscCall(MatShellGetContext(a, &context));
  PetscCall(run<Exterior>(context, [&](Exterior &e) { e.condensed(x, y); }));
  PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode condensed_vectors(Mat a, Vec *right, Vec *left) {
  void *context;
  PetscFunctionBeginUser;
  PetscCall(MatShellGetContext(a, &context));
  for (auto *target : {right, left})
    if (target) PetscCall(VecDuplicate(static_cast<Exterior *>(context)->unknowns(), target));
  PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode precondition(PC pc, Vec x, Vec y) {
  void *context;
  PetscFunctionBeginUser;
  PetscCall(PCShellGetContext(pc, &context));
  PetscCall(run<Exterior>(context, [&](Exterior &e) { e.precondition(x, y); }));
  PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace
Exterior::Exterior(const Mesh &m, Mat matrix, Mat close, std::vector<V3> points, Vec potential, Vec load,
                   int max_faces, bool matrix_free, const std::vector<PetscInt> &fixed,
                   const std::function<PetscInt(PetscInt)> &dof, bool warm_start)
    : stiffness(matrix), approximation(close), phi(potential), right(load), solver_points(std::move(points)),
      comm(m.comm), node_counts(m.size), node_begins(m.size) {
  PetscInt owned_nodes, global_nodes, first_node, last_node;
  PS_PETSC(VecGetLocalSize(phi, &owned_nodes));
  PS_PETSC(VecGetSize(phi, &global_nodes));
  PS_PETSC(VecGetOwnershipRange(phi, &first_node, &last_node));
  for (int periodic : m.options.periodic)
    require(!periodic, "Free-space Green function cannot be combined with periodic directions");
  std::vector<Triangle> local;
  for (const auto &c : m.cells)
    for (int face = 0; face < 4; ++face)
      if (c.neighbor_rank[face] < 0 && c.boundary[face] == 50) {
        Triangle t{};
        t.key = surface_key(c, face);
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
      }
  // Every rank takes as many triangles as the others, wherever its cells are. Their order is that of the keys.
  auto triangles = allgather_records(local, m.comm);
  const int total = mpi_count(triangles.size());
  require(total > 0, "Free space outside needs an outer boundary");
  require(matrix_free || total <= max_faces,
          "The outer boundary has " + std::to_string(total) + " faces, more than -bem_max_faces; coarsen the mesh there or "
          "increase the limit");
  std::sort(triangles.begin(), triangles.end(), [](const Triangle &a, const Triangle &b) { return a.key < b.key; });
  std::vector<int> begins(m.size + 1), counts(m.size);
  for (int r = 0; r <= m.size; ++r) begins[r] = static_cast<int>(static_cast<std::int64_t>(total) * r / m.size);
  for (int r = 0; r < m.size; ++r) counts[r] = begins[r + 1] - begins[r];
  const int first = begins[m.rank], count = counts[m.rank];
  local.assign(triangles.begin() + first, triangles.begin() + first + count);
  double area = 0;
  for (const auto &t : triangles) area += t.area;
  for (const auto &t : local) faces.push_back(t.key);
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
  PS_PETSC(VecSet(flux, 0));
  // Far away, the potential of a charge on a sphere of this radius falls off like 1/r: t = -phi / radius. The
  // variation along the surface takes about as much energy outside as inside, hence the factor 2. The multigrid is
  // built for the stiffness with this simple exterior.
  Vec robin;
  PS_PETSC(VecDuplicate(flux, &robin));
  PS_PETSC(VecSet(robin, -2 / std::sqrt(area / (4 * pi))));
  Vec diagonal;
  PS_PETSC(VecDuplicate(phi, &diagonal));
  PS_PETSC(MatMult(coupling, robin, diagonal));
  PS_PETSC(MatDiagonalSet(approximation, diagonal, ADD_VALUES));
  PS_PETSC(VecDestroy(&robin));
  PS_PETSC(VecDestroy(&diagonal));
  MatNullSpace near_null = nullptr;
  PS_PETSC(MatNullSpaceCreate(m.comm, PETSC_TRUE, 0, nullptr, &near_null));
  PS_PETSC(MatSetNearNullSpace(approximation, near_null));
  PS_PETSC(MatNullSpaceDestroy(&near_null));
  PS_PETSC(MatSetOption(approximation, MAT_SPD, PETSC_TRUE));
  PS_PETSC(KSPCreate(m.comm, &solver));
  PS_PETSC(KSPSetOptionsPrefix(solver, "exterior_"));
  // The multigrid may work in single precision, and is then not exactly linear. The type comes before the settings
  // below, because a later change of it would undo them.
  char type[128] = KSPFGMRES;
  PS_PETSC(ps::OptionsGetString(nullptr, nullptr, "-exterior_ksp_type", type, sizeof(type), nullptr));
  PS_PETSC(KSPSetType(solver, type));
  PS_PETSC(KSPSetPCSide(solver, PC_RIGHT)); // the tolerance is one for the residual itself
  PS_PETSC(KSPGMRESSetRestart(solver, 200));
  // A good conductor on a floating body has one very small eigenvalue. Without the second orthogonalization the
  // iteration then stagnates before it reaches the tolerance.
  PS_PETSC(KSPGMRESSetCGSRefinementType(solver, KSP_GMRES_CGS_REFINE_IFNEEDED));
  PS_PETSC(KSPSetTolerances(solver, 1e-10, 1e-13, PETSC_DEFAULT, 4000));
  if (matrix_free) {
    require(global_nodes <= std::numeric_limits<PetscInt>::max() - total,
            "Exterior block exceeds PETSc index range");
    PS_PETSC(VecDuplicate(flux, &external_trace));
    PS_PETSC(VecSet(external_trace, 0));
    PS_PETSC(VecDuplicate(flux, &single_layer));
    PS_PETSC(VecDuplicate(phi, &work));
    const auto rule = gauss(12);
    PetscScalar *own;
    PS_PETSC(VecGetArrayWrite(single_layer, &own));
    for (int i = 0; i < count; ++i) own[i] = kernels(local[i].center, local[i], true, rule)[0];
    PS_PETSC(VecRestoreArrayWrite(single_layer, &own));
    kernel = std::make_unique<ExteriorKernel>(m, stiffness, coupling, phi, flux, std::move(local), counts);
    PS_PETSC(MatCreateShell(m.comm, owned_nodes + count, owned_nodes + count,
                            global_nodes + total, global_nodes + total, kernel.get(), &system));
    PS_PETSC(MatShellSetOperation(system, MATOP_MULT, reinterpret_cast<void (*)(void)>(ExteriorKernel::mult)));
    PS_PETSC(MatShellSetOperation(system, MATOP_CREATE_VECS, reinterpret_cast<void (*)(void)>(ExteriorKernel::vectors)));
    Vec solutions[2] = {phi, flux}, loads[2] = {right, external_trace};
    PS_PETSC(VecCreateNest(m.comm, 2, nullptr, solutions, &both));
    PS_PETSC(VecCreateNest(m.comm, 2, nullptr, loads, &both_right));
  } else {
    condense(m, triangles, begins, first_node, last_node);
    PS_PETSC(MatCreateShell(m.comm, owned_nodes, owned_nodes, global_nodes, global_nodes, this, &system));
    PS_PETSC(MatShellSetOperation(system, MATOP_MULT, reinterpret_cast<void (*)(void)>(condensed_product)));
    PS_PETSC(MatShellSetOperation(system, MATOP_CREATE_VECS, reinterpret_cast<void (*)(void)>(condensed_vectors)));
    // PETSc adds several plain vectors at once, and the last bit of the sum then depends on where they lie in memory:
    // a restart would not go on bit by bit. Nested vectors it adds one after the other.
    PS_PETSC(VecCreateNest(m.comm, 1, nullptr, &phi, &both));
    PS_PETSC(VecCreateNest(m.comm, 1, nullptr, &work, &both_right));
  }
  PS_PETSC(KSPSetOperators(solver, system, system));
  PC outer;
  PS_PETSC(KSPGetPC(solver, &outer));
  PS_PETSC(PCSetOptionsPrefix(outer, "exterior_outer_"));
  PS_PETSC(PCSetType(outer, PCSHELL));
  PS_PETSC(PCShellSetContext(outer, this));
  PS_PETSC(PCShellSetApply(outer, ps::precondition));
  PS_PETSC(PCCreate(m.comm, &multigrid));
  PS_PETSC(PCSetOptionsPrefix(multigrid, "exterior_"));
  PS_PETSC(PCSetOperators(multigrid, approximation, approximation));
  PS_PETSC(PCSetType(multigrid, PCGAMG));
  PS_PETSC(PCSetCoordinates(multigrid, 3, owned_nodes, reinterpret_cast<PetscReal *>(solver_points.data())));
  PS_PETSC(PCSetFromOptions(multigrid));
  PS_PETSC(KSPSetFromOptions(solver));
  configure_initial_guess(solver, warm_start);
  record_solver_options(solver, multigrid);
  PS_PETSC(KSPSetErrorIfNotConverged(solver, PETSC_TRUE));
}
// (1/2 - K_BEM) phi + V t = 0 on the triangles, for the part of phi that vanishes far away, gives t = -response phi.
void Exterior::condense(const Mesh &m, const std::vector<Triangle> &triangles, const std::vector<int> &begins,
                        PetscInt first_node, PetscInt last_node) {
  std::vector<PetscInt> nodes; // of the triangles, in the order of the unknowns
  for (const auto &t : triangles) nodes.insert(nodes.end(), t.gid.begin(), t.gid.end());
  std::sort(nodes.begin(), nodes.end());
  nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  for (const auto node : nodes)
    if (node >= first_node && node < last_node) boundary_nodes.push_back(node - first_node);
  const int total = begins.back(), first = begins[m.rank], count = begins[m.rank + 1] - first,
            width = mpi_count(triangles.size() + nodes.size());
  std::vector<double> rows(static_cast<std::size_t>(count) * width);
  std::vector<std::array<int, 3>> column;
  for (const auto &t : triangles) {
    auto &c = column.emplace_back();
    for (int k = 0; k < 3; ++k)
      c[k] = total + static_cast<int>(std::lower_bound(nodes.begin(), nodes.end(), t.gid[k]) - nodes.begin());
  }
  const auto rule = gauss(12);
  parallel_for(static_cast<std::size_t>(count), [&](std::size_t i) {
    auto *row = &rows[i * width];
    for (int j = 0; j < total; ++j) {
      const bool self = first + static_cast<int>(i) == j;
      const auto kernel = kernels(triangles[first + i].center, triangles[j], self, rule);
      row[j] = kernel[0];
      for (int k = 0; k < 3; ++k) row[column[j][k]] += (self ? 1. / 6 : 0) - kernel[k + 1];
    }
  });
  // The products of both sides with one vector tell whether the elimination has kept its accuracy.
  std::vector<double> probe(nodes.size()), given(count), product(count), solution(total);
  for (std::size_t k = 0; k < probe.size(); ++k) probe[k] = 1 + .5 * std::sin(1. + k);
  const auto times_probe = [&](std::vector<double> &result) {
    for (int i = 0; i < count; ++i) result[i] = std::inner_product(probe.begin(), probe.end(), &rows[static_cast<std::size_t>(i) * width + total], 0.);
  };
  times_probe(given);
  std::vector<double> single(static_cast<std::size_t>(count) * total);
  for (int i = 0; i < count; ++i) std::copy_n(&rows[static_cast<std::size_t>(i) * width], total, &single[static_cast<std::size_t>(i) * total]);
  eliminate(rows, width, begins, m.rank, m.comm);
  times_probe(product);
  std::vector<int> counts(m.size);
  for (int r = 0; r < m.size; ++r) counts[r] = begins[r + 1] - begins[r];
  MPI_Allgatherv(product.data(), count, MPI_DOUBLE, solution.data(), counts.data(), begins.data(), MPI_DOUBLE, m.comm);
  std::array<double, 2> error{};
  for (int i = 0; i < count; ++i) {
    const double back = std::inner_product(solution.begin(), solution.end(), &single[static_cast<std::size_t>(i) * total], 0.);
    error[0] += (back - given[i]) * (back - given[i]);
    error[1] += given[i] * given[i];
  }
  MPI_Allreduce(MPI_IN_PLACE, error.data(), 2, MPI_DOUBLE, MPI_SUM, m.comm);
  require(error[0] <= 1e-20 * error[1], "The free-space boundary matrix is too ill-conditioned; make the outer mesh more even");
  const int own_nodes = mpi_count(boundary_nodes.size());
  MPI_Allgather(&own_nodes, 1, MPI_INT, node_counts.data(), 1, MPI_INT, m.comm);
  for (int r = 1; r < m.size; ++r) node_begins[r] = node_begins[r - 1] + node_counts[r - 1];
  response.rows = count;
  response.stride = mpi_count((nodes.size() + 15) / 16 * 16);
  response.value.assign(static_cast<std::size_t>(count) * response.stride, 0);
  for (int i = 0; i < count; ++i)
    std::copy_n(&rows[static_cast<std::size_t>(i) * width + total], nodes.size(), &response.value[static_cast<std::size_t>(i) * response.stride]);
  own_trace.resize(own_nodes);
  trace.resize(response.stride);
  PS_PETSC(VecDuplicate(flux, &outflow));
  PS_PETSC(VecDuplicate(phi, &work));
}
Exterior::~Exterior() {
  KSPDestroy(&solver);
  PCDestroy(&multigrid);
  for (auto *vector : {&flux, &external_potential, &external_trace, &outflow, &work, &single_layer, &both, &both_right})
    VecDestroy(vector);
  for (auto *matrix : {&system, &coupling, &approximation}) MatDestroy(matrix);
}
void Exterior::setup_solver(bool shared) {
  PetscBool gamg, flexible;
  PS_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(multigrid), PCGAMG, &gamg));
  PS_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(solver), KSPFGMRES, &flexible));
  const auto points = std::move(solver_points);
  if (node_counts.size() > 1 && shared && gamg && flexible) {
    team = std::make_unique<NodeSolver>(approximation, approximation, points);
    PetscInt first, last;
    PS_PETSC(VecGetOwnershipRange(phi, &first, &last));
    std::vector<PetscInt> rows(last - first);
    std::iota(rows.begin(), rows.end(), first);
    team->connect(rows, mpi_count(rows.size()));
    shares.resize(rows.size());
    values.resize(rows.size());
  } else PS_PETSC(PCSetUp(multigrid));
  PS_PETSC(KSPSetUp(solver));
}
// t = -response x
void Exterior::respond(Vec x, Vec t) {
  const PetscScalar *all;
  PetscScalar *result;
  PS_PETSC(VecGetArrayRead(x, &all));
  for (std::size_t k = 0; k < own_trace.size(); ++k) own_trace[k] = -all[boundary_nodes[k]];
  PS_PETSC(VecRestoreArrayRead(x, &all));
  MPI_Allgatherv(own_trace.data(), mpi_count(own_trace.size()), MPI_DOUBLE, trace.data(), node_counts.data(), node_begins.data(),
                 MPI_DOUBLE, comm);
  PS_PETSC(VecGetArrayWrite(t, &result));
  multiply(response, trace.data(), result);
  PS_PETSC(VecRestoreArrayWrite(t, &result));
}
void Exterior::condensed(Vec nested_x, Vec nested_y) {
  Vec x, y;
  PS_PETSC(VecNestGetSubVec(nested_x, 0, &x));
  PS_PETSC(VecNestGetSubVec(nested_y, 0, &y));
  respond(x, outflow);
  PS_PETSC(MatMult(stiffness, x, y));
  PS_PETSC(MatMultAdd(coupling, outflow, y, y));
}
// Of the nodes alone the multigrid for the approximation; of both unknowns the inverse of
// [approximation, coupling; 0, diagonal of V].
void Exterior::precondition(Vec x, Vec y) {
  Vec xp, xt, yp, yt;
  PS_PETSC(VecNestGetSubVec(x, 0, &xp));
  PS_PETSC(VecNestGetSubVec(y, 0, &yp));
  if (!kernel) return smooth(xp, yp);
  PS_PETSC(VecNestGetSubVec(x, 1, &xt));
  PS_PETSC(VecNestGetSubVec(y, 1, &yt));
  PS_PETSC(VecPointwiseDivide(yt, xt, single_layer));
  PS_PETSC(MatMult(coupling, yt, work));
  PS_PETSC(VecAYPX(work, -1, xp));
  smooth(work, yp);
}
void Exterior::smooth(Vec x, Vec y) {
  if (!team) {
    PS_PETSC(PCApply(multigrid, x, y));
    return;
  }
  const PetscScalar *given;
  PetscScalar *result;
  PS_PETSC(VecGetArrayRead(x, &given));
  std::copy_n(given, shares.size(), shares.begin());
  PS_PETSC(VecRestoreArrayRead(x, &given));
  team->precondition(shares, values);
  PS_PETSC(VecGetArrayWrite(y, &result));
  std::copy(values.begin(), values.end(), result);
  PS_PETSC(VecRestoreArrayWrite(y, &result));
}
void Exterior::solve(PetscInt &iterations, double &relative_residual) {
  double nr, nb;
  if (!kernel) {
    PS_PETSC(VecCopy(right, work));
    if (external_potential) {
      respond(external_potential, outflow);
      PS_PETSC(MatMultAdd(coupling, outflow, work, work));
    }
  }
  // Updating a VecNest child does not invalidate the parent's cached norm.
  // Assemble the parent through the public API before KSP computes ||b||.
  PS_PETSC(VecAssemblyBegin(both_right));
  PS_PETSC(VecAssemblyEnd(both_right));
  PS_PETSC(VecNorm(both_right, NORM_2, &nb));
  PS_PETSC(KSPSolve(solver, both_right, both));
  if (kernel) {
    Vec residual;
    PS_PETSC(VecDuplicate(both_right, &residual));
    PS_PETSC(MatMult(system, both, residual));
    PS_PETSC(VecAXPY(residual, -1, both_right));
    PS_PETSC(VecAssemblyBegin(residual));
    PS_PETSC(VecAssemblyEnd(residual));
    PS_PETSC(VecNorm(residual, NORM_2, &nr));
    PS_PETSC(VecDestroy(&residual));
  } else {
    PS_PETSC(VecCopy(phi, work));
    if (external_potential) PS_PETSC(VecAXPY(work, -1, external_potential));
    respond(work, flux);
    PS_PETSC(MatMult(stiffness, phi, work));
    PS_PETSC(MatMultAdd(coupling, flux, work, work));
    PS_PETSC(VecAXPY(work, -1, right));
    PS_PETSC(VecNorm(work, NORM_2, &nr));
  }
  PS_PETSC(KSPGetIterationNumber(solver, &iterations));
  relative_residual = nr / std::max(nb, 1e-30);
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
  if (!kernel) return;
  Vec none, rows, parts[2], results[2], from, to;
  PS_PETSC(VecDuplicate(flux, &none));
  PS_PETSC(VecSet(none, 0));
  PS_PETSC(VecDuplicate(given, &rows));
  parts[0] = external_potential, parts[1] = none;
  results[0] = rows, results[1] = external_trace;
  PS_PETSC(VecCreateNest(comm, 2, nullptr, parts, &from));
  PS_PETSC(VecCreateNest(comm, 2, nullptr, results, &to));
  PS_PETSC(MatMult(system, from, to));
  for (auto *vector : {&from, &to, &rows, &none}) PS_PETSC(VecDestroy(vector));
}
double Exterior::energy(Vec potential) const {
  Vec boundary;
  PS_PETSC(VecDuplicate(potential, &boundary));
  PS_PETSC(MatMult(coupling, flux, boundary));
  double energy, external = 0;
  PS_PETSC(VecDot(potential, boundary, &energy));
  if (external_potential) PS_PETSC(VecDot(external_potential, boundary, &external));
  energy -= external;
  PS_PETSC(VecDestroy(&boundary));
  return .5 * energy;
}
} // namespace ps
