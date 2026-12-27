#pragma once
#include "multigrid.hpp"
#include "node_team.hpp"
#include <memory>

namespace ps {
// Conjugate gradients with a multigrid preconditioner, for a symmetric positive definite matrix. Ranks of
// the first node solve on common arrays: the parts of the matrix are so small that an iteration consists of
// many short exchanges, and as messages these would take longer than the arithmetic. All other ranks hand
// in their part of the right-hand side and get their part of the solution.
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
  // points: of the rows that this rank owns. Collective.
  NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points, const Shape &shape);
  NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points)
      : NodeSolver(matrix, preconditioned, points, Shape()) {}
  ~NodeSolver();
  NodeSolver(const NodeSolver &) = delete;
  NodeSolver &operator=(const NodeSolver &) = delete;
  // x holds the initial guess on entry. Collective, with the same report on every rank.
  Report solve(Vec b, Vec x, const Limits &limits);
  int ranks() const { return ranks_; }                     // that solve
  const std::vector<int> &sizes() const { return sizes_; } // rows of the levels, from the finest to the coarsest
  double amplification() const { return amplification_; }  // of a residual by the multigrid, about
  bool single_precision() const { return single_; }        // in the multigrid

private:
  struct Preconditioner;
  template <class T> struct Multigrid;
  MPI_Comm comm_ = MPI_COMM_NULL;
  int ranks_ = 0;
  bool alone_ = true; // every rank solves
  std::vector<int> sizes_;
  double amplification_ = 0;
  bool single_ = true;
  std::unique_ptr<NodeTeam> team_; // null on the ranks that do not solve
  // This rank's rows of the matrix, and vectors of as many entries; rounded up to a multiple of 16.
  int rows_ = 0;
  SlicedRows<double> matrix_;
  SharedVector<double> common_; // the direction of the iteration, and x
  LineVector<double> b_, r_, z_, w_;
  std::unique_ptr<Preconditioner> preconditioner_;
  Vec b_part_ = nullptr, x_part_ = nullptr;
  VecScatter hand_in_ = nullptr;
  Report iterate(const Limits &limits);
};
} // namespace ps
