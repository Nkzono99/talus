#pragma once
#include "mesh.hpp"
#include "node_solver.hpp"
#include <memory>
#include <functional>
#include <map>
#include <vector>

namespace ps {
struct ExteriorKernel;
// The empty space outside the box, by an integral over its boundary (docs/design.md). The unknowns are the potential of
// the nodes and its normal derivative on the outer faces. Dense matrices, up to max_faces, give the second as a
// linear function of the first, and the solver sees the nodes alone. Matrix-free, it iterates on both.
class Exterior {
public:
  struct Triangle;
  // stiffness, phi and load stay with the caller. approximation: a matrix close to the stiffness for the multigrid, which
  // this takes over. points: of the owned rows.
  Exterior(const Mesh &, Mat stiffness, Mat approximation, std::vector<V3> points, Vec phi, Vec load, int max_faces,
           bool matrix_free, const std::vector<PetscInt> &fixed, const std::function<PetscInt(PetscInt)> &dof, bool warm_start);
  ~Exterior();
  Exterior(const Exterior &) = delete;
  Exterior &operator=(const Exterior &) = delete;
  void solve(PetscInt &iterations, double &relative_residual);
  void setup_solver(bool shared); // shared: several ranks use the multigrid on common memory
  const NodeSolver *solving_team() const { return team.get(); }
  // Part of the potential whose sources lie outside, by row: only the rest goes to zero far away, and flux and energy
  // are those of the rest. Collective.
  void set_external_potential(Vec);
  double energy(Vec phi) const;
  // The normal derivative on every outer face, sorted by surface_key. With the potential it is the
  // whole solution: the energy needs it, and the next solve starts from it. Collective.
  std::map<std::uint64_t, double> solution_flux() const;
  void restore_flux(const std::map<std::uint64_t, double> &);
  void condensed(Vec x, Vec y); // y = the matrix of the nodes alone times x
  void precondition(Vec x, Vec y);
  Vec unknowns() const { return both; }

private:
  Mat stiffness, approximation, coupling = nullptr, system = nullptr;
  Vec phi, right, flux = nullptr, external_potential = nullptr, work = nullptr;
  Vec both = nullptr, both_right = nullptr;             // nested: the unknowns of the solver and the right-hand side
  Vec external_trace = nullptr, single_layer = nullptr; // matrix-free
  KSP solver = nullptr;
  PC multigrid = nullptr;
  std::unique_ptr<NodeSolver> team; // applies the multigrid instead of PETSc
  std::vector<V3> solver_points;    // of the owned rows, until the solver is ready
  std::vector<double> shares, values;
  std::unique_ptr<ExteriorKernel> kernel;
  std::vector<std::uint64_t> faces;     // surface_key of each local entry of flux
  MPI_Comm comm;
  // The condensed matrix: t in the triangles of this rank for phi in the nodes of all triangles.
  DenseRows<double> response;
  std::vector<PetscInt> boundary_nodes; // of them, the owned rows
  std::vector<int> node_counts, node_begins;
  std::vector<double> own_trace;
  LineVector<double> trace;
  Vec outflow = nullptr;
  void condense(const Mesh &, const std::vector<Triangle> &, const std::vector<int> &begins, PetscInt first_node, PetscInt last_node);
  void respond(Vec x, Vec t);
  void smooth(Vec x, Vec y);
};
} // namespace ps
