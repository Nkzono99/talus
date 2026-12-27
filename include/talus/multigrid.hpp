#pragma once
#include "sparse_kernels.hpp"

namespace ps {
// The points in the order of a space-filling curve: any stretch of the order is a compact set of points.
std::vector<int> curve_order(const std::vector<V3> &points);

SparseRows transposed(const SparseRows &a, int columns);
SparseRows product(const SparseRows &a, const SparseRows &b, int columns_of_b);

// A symmetric matrix with a unit diagonal, and how a correction on the next, coarser level is
// interpolated to this one.
struct GridLevel {
  SparseRows matrix, prolongation;
  double largest_eigenvalue = 0; // of the matrix, estimated
};
// Smoothed aggregation for a symmetric matrix A. The levels follow from A alone, whatever the
// number of ranks.
struct GridHierarchy {
  std::vector<double> scale;     // S, a diagonal matrix: the finest level is S A S
  std::vector<GridLevel> levels; // the finest first; none if the matrix is small
  SparseRows coarsest;           // the matrix of the level that is solved exactly; it may have no row
  double growth = 1;             // of the square of a unit vector of the coarsest level on the finest, at most
};
// largest: the most rows that the coarsest level may have.
GridHierarchy build_hierarchy(SparseRows matrix, int largest);
} // namespace ps
