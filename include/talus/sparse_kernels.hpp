#pragma once
#include "types.hpp"
#include <new>

namespace ps {
// A sparse matrix by rows.
struct SparseRows {
  std::vector<int> offset{0}, column;
  std::vector<double> value;
  int rows() const { return static_cast<int>(offset.size()) - 1; }
};

// Memory that starts a cache line.
template <class T> struct LineAllocator {
  using value_type = T;
  LineAllocator() = default;
  template <class U> LineAllocator(const LineAllocator<U> &) {}
  T *allocate(std::size_t n) { return static_cast<T *>(::operator new(n * sizeof(T), std::align_val_t(64))); }
  void deallocate(T *p, std::size_t) { ::operator delete(p, std::align_val_t(64)); }
  template <class U> bool operator==(const LineAllocator<U> &) const { return true; }
  template <class U> bool operator!=(const LineAllocator<U> &) const { return false; }
};
template <class T> using LineVector = std::vector<T, LineAllocator<T>>;

// The rows in slices of as many as a vector register holds. Entry k of row i of slice s is at
// begin[s] + k * lanes + i; short rows end with zeros. The few rows that are much longer than the
// others, those of the conductors, are kept apart.
template <class T> struct SlicedRows {
  static constexpr int lanes = 64 / sizeof(T);
  struct LongRow {
    int row;
    std::vector<int> column;
    std::vector<T> value;
  };
  std::vector<int> begin{0};
  LineVector<int> column;
  LineVector<T> value;
  std::vector<LongRow> long_rows;
  SlicedRows() = default;
  explicit SlicedRows(const SparseRows &rows);
};
// Full rows, each with zeros up to a multiple of 16 entries.
template <class T> struct DenseRows {
  int rows = 0, stride = 0;
  LineVector<T> value;
};
// The result has room for whole slices, x of the dense product for the stride of the rows. The
// vector code and the scalar code agree to the last bit.
template <class T> void multiply(const SlicedRows<T> &a, const T *x, T *y);         // y = A x
template <class T> void subtract_product(const SlicedRows<T> &a, const T *x, T *y); // y -= A x
void multiply(const DenseRows<float> &a, const float *x, float *y);
void multiply(const DenseRows<double> &a, const double *x, double *y);
// Of a multiple of 8 entries.
double dot_product(const double *a, const double *b, int count);
void subtract_multiple(double factor, const double *x, double *y, int count); // y -= factor x
// The same for several x one after the other, stride entries apart, and for any count.
void subtract_multiples(const double *factors, const double *x, std::size_t stride, int rows, double *y, int count);
} // namespace ps
