#pragma once
#include "multigrid.hpp"
#include "node_team.hpp"
#include "row_exchange.hpp"
#include <memory>

namespace ps {
// Conjugate gradients with a multigrid preconditioner, for a symmetric positive definite matrix. Ranks of
// the first node solve on common arrays: the parts of the matrix are so small that an iteration consists of
// many short exchanges, and as messages these would take longer than the arithmetic. The right-hand side comes
// to them directly from all ranks that have a share in it, and so does the solution to those that need it.
class NodeSolver {
public:
  struct Limits {
    double relative, absolute; // for the norm of the residual, against that of the right-hand side and by itself
    int iterations;
  };
  struct Report {
    int iterations = 0;
    double residual = 0, load = 0; // the norms of b - A x and of b
  };
  struct Shape {
    // Entries of a matrix for each rank that works on it, at least: with less, waiting outweighs the work.
    int least = 3000;
    // Entries of the inverse on the coarsest level for each rank, at most. It bounds the size of that level.
    int most = 80000;
    // The multigrid works in single precision if it amplifies no residual by more than this. A body of high
    // conductivity that touches no electrode has a mode that costs next to no energy: its constant potential.
    double amplification = 1e8;
  };
  // The multigrid is built for the matrix "preconditioned": the matrix itself or one close to it.
  // points: of the rows that this rank owns. common: a few rows whose solution goes to all ranks. Collective.
  NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points, const std::vector<PetscInt> &common,
             const Shape &shape);
  NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points, const std::vector<PetscInt> &common = {})
      : NodeSolver(matrix, preconditioned, points, common, Shape()) {}
  ~NodeSolver();
  NodeSolver(const NodeSolver &) = delete;
  NodeSolver &operator=(const NodeSolver &) = delete;
  // The calls below are collective. The values of a rank belong to the rows that it named here, each once; in the
  // first `often` of them it has a share of the right-hand side in every solve.
  void connect(const std::vector<PetscInt> &rows, int often);
  // The part of the right-hand side that stays the same, as the sum of what the ranks give. A row that is not zero
  // in the sum of fixed has nothing else.
  void set_constant(const std::vector<double> &shares, const std::vector<double> &fixed);
  // The start of the next solve, again as a sum. Without this call it is the last solution, and at first zero.
  void set_start(const std::vector<double> &shares);
  // The right-hand side is the constant part and the shares of all ranks: in all their rows, or in the first ones.
  // charges: more of it in the common rows, the same on every rank. So is the report.
  Report solve(const std::vector<double> &shares, bool all, const std::vector<double> &charges, const Limits &limits,
               std::vector<double> &values, std::vector<double> &common);
  // One cycle of the multigrid for the sum of the shares, as the preconditioner of an iteration elsewhere. In single
  // precision it is not exactly linear. The next solve needs set_start.
  void precondition(const std::vector<double> &shares, std::vector<double> &values);
  int ranks() const { return ranks_; }                     // that solve
  const std::vector<int> &sizes() const { return sizes_; } // rows of the levels, from the finest to the coarsest
  double amplification() const { return amplification_; }  // of a residual by the multigrid, about
  bool single_precision() const { return single_; }        // in the multigrid

private:
  struct Preconditioner;
  template <class T> struct Multigrid;
  MPI_Comm comm_ = MPI_COMM_NULL;
  int ranks_ = 0;
  std::vector<int> sizes_;
  double amplification_ = 0;
  bool single_ = true;
  std::unique_ptr<NodeTeam> team_; // null on the ranks that do not solve
  // This rank's rows of the matrix, and vectors of as many entries; rounded up to a multiple of 16.
  int rows_ = 0;
  SlicedRows<double> matrix_;
  SharedVector<double> common_; // the direction of the iteration, and x
  LineVector<double> b_, r_, z_, w_, constant_, free_; // free_: 0 in the fixed rows, 1 elsewhere
  std::unique_ptr<Preconditioner> preconditioner_;
  std::vector<PetscInt> mine_; // the rows that this rank solves for
  std::vector<PetscInt> followed_; // the common rows
  struct Followed { int number, row; }; // of the common rows that this rank solves for, and its row
  std::vector<Followed> followed_here_;
  double *followed_values_ = nullptr; // for the team
  std::unique_ptr<RowExchange> exchange_;
  void collect_shares(const std::vector<double> &shares, bool all, double *sums);
  Report iterate(const Limits &limits);
};
} // namespace ps
