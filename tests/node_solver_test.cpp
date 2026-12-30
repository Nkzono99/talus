// The multigrid solver on shared memory: its kernels, its levels, and its solutions against known ones, for
// every number of ranks that the test is started with.
#include "talus/node_solver.hpp"
#include "talus/distributed.hpp"
#include "talus/field.hpp"
#include "talus/particle_kernels.hpp"
#include "talus/random.hpp"
#include <algorithm>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>

namespace {
using namespace ps;
void check(bool ok, const std::string &what) { require(ok, "Verification failed: " + what); }
template <class T> bool same_bits(const std::vector<T> &a, const std::vector<T> &b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0;
}
// Rows of very different lengths: some empty, one longer than the slices take.
SparseRows random_rows(int rows, int columns, Random &rng) {
  SparseRows a;
  for (int i = 0; i < rows; ++i) {
    const double fraction = i % 7 == 3 ? 0 : i == rows / 2 ? .9 : 12. / columns;
    for (int j = 0; j < columns; ++j)
      if (rng.uniform() < fraction) {
        a.column.push_back(j);
        a.value.push_back(rng.uniform() - .3);
      }
    a.offset.push_back(static_cast<int>(a.column.size()));
  }
  return a;
}
std::vector<double> full(const SparseRows &a, int columns) {
  std::vector<double> result(static_cast<std::size_t>(a.rows()) * columns);
  for (int i = 0; i < a.rows(); ++i)
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) result[static_cast<std::size_t>(i) * columns + a.column[k]] += a.value[k];
  return result;
}

template <class T> void check_slices(const SparseRows &rows, int columns, Random &rng) {
  const SlicedRows<T> sliced(rows);
  const int n = (rows.rows() + 15) / 16 * 16;
  std::vector<T> x(columns), start(n);
  for (auto &v : x) v = static_cast<T>(rng.uniform() - .5);
  for (auto &v : start) v = static_cast<T>(rng.uniform() - .5);
  std::array<std::vector<T>, 2> product, difference;
  for (const bool vector : {false, true}) {
    allow_vector_kernels(vector);
    product[vector] = difference[vector] = start;
    multiply(sliced, x.data(), product[vector].data());
    subtract_product(sliced, x.data(), difference[vector].data());
  }
  check(same_bits(product[0], product[1]) && same_bits(difference[0], difference[1]),
        "vector and scalar products of a sparse matrix differ");
  for (int i = 0; i < rows.rows(); ++i) {
    double sum = 0, size = 0;
    for (int k = rows.offset[i]; k < rows.offset[i + 1]; ++k) {
      sum += rows.value[k] * x[rows.column[k]];
      size += std::abs(rows.value[k] * x[rows.column[k]]);
    }
    const double error = 300 * std::numeric_limits<T>::epsilon() * (size + 1);
    check(std::abs(product[0][i] - sum) <= error && std::abs(difference[0][i] - (start[i] - sum)) <= error,
          "product of a sparse matrix");
  }
}
template <class T> void check_full(int rows, Random &rng) {
  DenseRows<T> a;
  a.rows = rows;
  a.stride = 48;
  LineVector<T> x(a.stride);
  for (int i = 0; i < rows * a.stride; ++i) a.value.push_back(static_cast<T>(rng.uniform() - .5));
  for (auto &v : x) v = static_cast<T>(rng.uniform() - .5);
  std::array<std::vector<T>, 2> y;
  for (const bool vector : {false, true}) {
    allow_vector_kernels(vector);
    y[vector].assign(rows, 0);
    multiply(a, x.data(), y[vector].data());
  }
  check(same_bits(y[0], y[1]), "vector and scalar products of a full matrix differ");
  for (int i = 0; i < rows; ++i) {
    double sum = 0;
    for (int j = 0; j < a.stride; ++j) sum += double(a.value[i * a.stride + j]) * x[j];
    check(std::abs(y[0][i] - sum) < 100 * std::numeric_limits<T>::epsilon(), "product of a full matrix");
  }
}
void check_kernels() {
  auto rng = Random::initial_count(1, 0);
  for (const int rows : {1, 11, 15, 16, 100, 333}) { // the last of 11 rows is empty
    const auto a = random_rows(rows, 400, rng);
    check_slices<double>(a, 400, rng);
    check_slices<float>(a, 400, rng);
  }
  for (const int rows : {1, 4, 7, 50}) {
    check_full<float>(rows, rng);
    check_full<double>(rows, rng);
  }
  std::vector<double> a(64), b(64);
  for (int i = 0; i < 64; ++i) {
    a[i] = rng.uniform() - .5;
    b[i] = rng.uniform() - .5;
  }
  std::vector<double> several(7 * 160); // rows: one with factors and values, and six to subtract from it
  for (auto &v : several) v = rng.uniform() - .5;
  std::array<std::vector<double>, 2> result;
  for (const bool vector : {false, true}) {
    allow_vector_kernels(vector);
    result[vector] = b;
    subtract_multiple(.7, a.data(), result[vector].data(), 56);
    result[vector].push_back(dot_product(a.data(), b.data(), 64));
    for (const int count : {5, 64, 77, 152}) {
      auto values = several;
      subtract_multiples(several.data(), &several[160], 160, 6, values.data(), count);
      for (int i = 0; i < 160; ++i) {
        double expected = several[i];
        for (int k = 0; k < 6 && i < count; ++k) expected -= several[k] * several[160 * (k + 1) + i];
        check(std::abs(values[i] - expected) < 1e-14, "several updates");
      }
      result[vector].insert(result[vector].end(), values.begin(), values.begin() + 160);
    }
  }
  check(same_bits(result[0], result[1]), "vector and scalar updates differ");
  check(std::abs(result[0][64] - std::inner_product(a.begin(), a.end(), b.begin(), 0.)) < 1e-14, "dot product");
  for (int i = 0; i < 64; ++i) check(std::abs(result[0][i] - (b[i] - (i < 56 ? .7 * a[i] : 0))) < 1e-15, "update");
}

// Seven-point Poisson matrix of a box with n points along each axis. Two of its faces are at a fixed
// potential; the permittivity jumps by 100 across the middle. The points of a body, a cube, may be one
// unknown, the last one, that is coupled to everything around the body. Or the coupling within the cube is
// larger by a factor, as in a body of high conductivity.
struct Problem {
  SparseRows matrix, block; // block: without the coupling to the body
  std::vector<V3> points;
};
Problem box(int n, bool body, double factor = 1) {
  std::vector<int> unknown(n * n * n, -1);
  Problem p;
  const auto in_cube = [&](int i, int j, int k) {
    return std::min({i, j, k}) >= n / 4 && std::max({i, j, k}) <= n / 2;
  };
  const auto inside = [&](int i, int j, int k) { return body && in_cube(i, j, k); };
  for (int id = 0; id < n * n * n; ++id) {
    const int i = id % n, j = id / n % n, k = id / n / n;
    if (inside(i, j, k)) continue;
    unknown[id] = static_cast<int>(p.points.size());
    p.points.push_back({double(i), double(j), double(k)});
  }
  if (body) p.points.push_back({n / 3., n / 3., n / 3.});
  const int rows = static_cast<int>(p.points.size());
  std::vector<std::map<int, double>> row(rows);
  for (int id = 0; id < n * n * n; ++id) {
    const std::array<int, 3> at{id % n, id / n % n, id / n / n};
    for (int d = 0; d < 3; ++d) {
      auto next = at;
      if (++next[d] == n) continue;
      const int a = unknown[id] < 0 ? rows - 1 : unknown[id], to = unknown[next[0] + n * (next[1] + n * next[2])];
      const int b = to < 0 ? rows - 1 : to;
      if (a == b) continue;
      double coupling = std::max(at[2], next[2]) <= n / 2 ? 100 : 1;
      if (in_cube(at[0], at[1], at[2]) && in_cube(next[0], next[1], next[2])) coupling *= factor;
      const auto fixed = [&](int z) { return z == 0 || z == n - 1; };
      const bool fixed_a = fixed(at[2]), fixed_b = fixed(next[2]);
      if (!fixed_a) row[a][a] += coupling;
      if (!fixed_b) row[b][b] += coupling;
      if (!fixed_a && !fixed_b) {
        row[a][b] -= coupling;
        row[b][a] -= coupling;
      }
    }
  }
  for (int i = 0; i < rows; ++i) {
    if (row[i].empty()) row[i][i] = 1; // a fixed potential
    for (const auto &[j, value] : row[i]) {
      p.matrix.column.push_back(j);
      p.matrix.value.push_back(value);
      if (body && i != j && (i == rows - 1 || j == rows - 1)) continue;
      p.block.column.push_back(j);
      p.block.value.push_back(value);
    }
    p.matrix.offset.push_back(static_cast<int>(p.matrix.column.size()));
    p.block.offset.push_back(static_cast<int>(p.block.column.size()));
  }
  return p;
}

void check_levels() {
  const auto p = box(12, false);
  const int n = p.matrix.rows();
  auto order = curve_order(p.points);
  double jump = 0;
  for (int i = 1; i < n; ++i) jump += norm(p.points[order[i]] - p.points[order[i - 1]]);
  check(jump / n < 1.5, "neighbors on the curve are far apart");
  std::sort(order.begin(), order.end());
  for (int i = 0; i < n; ++i) check(order[i] == i, "the curve misses a point");
  const auto hierarchy = build_hierarchy(p.matrix, 30);
  check(hierarchy.levels.size() >= 2 && hierarchy.coarsest.rows() <= 30, "number of levels");
  for (std::size_t l = 0; l < hierarchy.levels.size(); ++l) {
    const auto &level = hierarchy.levels[l];
    const auto &next = l + 1 < hierarchy.levels.size() ? hierarchy.levels[l + 1].matrix : hierarchy.coarsest;
    const int rows = level.matrix.rows(), columns = next.rows();
    const auto a = full(level.matrix, rows), q = full(level.prolongation, columns), c = full(next, columns);
    const auto t = full(transposed(level.prolongation, columns), rows);
    double worst = 0, largest = 0;
    std::vector<double> aq(static_cast<std::size_t>(rows) * columns);
    for (int i = 0; i < rows; ++i)
      for (int k = 0; k < rows; ++k)
        if (const double value = a[static_cast<std::size_t>(i) * rows + k]; value != 0)
          for (int j = 0; j < columns; ++j) aq[static_cast<std::size_t>(i) * columns + j] += value * q[static_cast<std::size_t>(k) * columns + j];
    for (int i = 0; i < columns; ++i)
      for (int j = 0; j < columns; ++j) {
        double sum = 0;
        for (int k = 0; k < rows; ++k) sum += t[static_cast<std::size_t>(i) * rows + k] * aq[static_cast<std::size_t>(k) * columns + j];
        worst = std::max(worst, std::abs(sum - c[static_cast<std::size_t>(i) * columns + j]));
      }
    check(worst < 1e-12, "a coarse matrix is not P^T A P");
    // Not below the Rayleigh quotients, and not above the sum of the absolute values in a row.
    auto rng = Random::initial_count(2, l);
    std::vector<double> x(rows), y(rows);
    for (auto &v : x) v = rng.uniform() - .5;
    double quotient = 0;
    for (int step = 0; step < 60; ++step) {
      for (int i = 0; i < rows; ++i) {
        y[i] = 0;
        double sum = 0;
        for (int k = level.matrix.offset[i]; k < level.matrix.offset[i + 1]; ++k) {
          y[i] += level.matrix.value[k] * x[level.matrix.column[k]];
          sum += std::abs(level.matrix.value[k]);
        }
        largest = std::max(largest, sum);
      }
      quotient = std::inner_product(x.begin(), x.end(), y.begin(), 0.) / std::inner_product(x.begin(), x.end(), x.begin(), 0.);
      const double length = std::sqrt(std::inner_product(y.begin(), y.end(), y.begin(), 0.));
      for (int i = 0; i < rows; ++i) x[i] = y[i] / length;
    }
    check(level.largest_eigenvalue > .99 * quotient && level.largest_eigenvalue <= 1.000001 * largest, "largest eigenvalue");
  }
}

// Without a fixed potential a constant costs no energy. The coarsest level has to keep it, also with couplings
// that are weak or, as between some corners of flat tetrahedra, have the other sign.
void check_constant() {
  auto p = box(12, false);
  auto &a = p.matrix;
  auto rng = Random::initial_count(5, 0);
  std::map<std::pair<int, int>, double> factor;
  for (int i = 0; i < a.rows(); ++i) {
    double sum = 0;
    int diagonal = -1;
    for (int k = a.offset[i]; k < a.offset[i + 1]; ++k) {
      const int j = a.column[k];
      if (j == i) diagonal = k;
      else {
        const auto pair = std::make_pair(std::min(i, j), std::max(i, j));
        if (!factor.count(pair)) {
          const double kind = p.points[i][0] != p.points[j][0] ? 0 : rng.uniform(); // along x all are strong
          factor[pair] = kind < .4 ? 1 : kind < .8 ? .05 : -.02;
        }
        sum += a.value[k] *= factor[pair];
      }
    }
    if (sum != 0) a.value[diagonal] = -sum; // the rows of fixed potentials have no couplings
  }
  const auto hierarchy = build_hierarchy(a, 30);
  const int n = hierarchy.coarsest.rows();
  check(n > 1 && hierarchy.levels.size() >= 2, "levels without a fixed potential");
  auto c = full(hierarchy.coarsest, n);
  double smallest = 1; // pivot of an elimination
  for (int k = 0; k < n; ++k) {
    smallest = std::min(smallest, c[k * n + k]);
    for (int i = k + 1; i < n; ++i)
      for (int j = n - 1; j >= k; --j) c[i * n + j] -= c[i * n + k] / c[k * n + k] * c[k * n + j];
  }
  check(std::abs(smallest) < 1e-10, "energy of a constant on the coarsest level, " + std::to_string(smallest));
}

Mat matrix_of(const SparseRows &rows, int begin, int end) {
  std::vector<PetscInt> i, j;
  std::vector<double> value;
  for (int row = begin; row < end; ++row)
    for (int k = rows.offset[row]; k < rows.offset[row + 1]; ++k) {
      i.push_back(row);
      j.push_back(rows.column[k]);
      value.push_back(rows.value[k]);
    }
  Mat a;
  PS_PETSC(MatCreate(PETSC_COMM_WORLD, &a));
  PS_PETSC(MatSetSizes(a, end - begin, end - begin, rows.rows(), rows.rows()));
  PS_PETSC(MatSetType(a, MATAIJ));
  PS_PETSC(MatSetPreallocationCOO(a, static_cast<PetscCount>(i.size()), i.data(), j.data()));
  PS_PETSC(MatSetValuesCOO(a, value.data(), INSERT_VALUES));
  return a;
}
// With vectors: each rank has the right-hand side of its own rows, and gets the solution for them.
NodeSolver::Report solve(NodeSolver &solver, Vec b, Vec x, const NodeSolver::Limits &limits) {
  PetscInt begin, end;
  PS_PETSC(VecGetOwnershipRange(b, &begin, &end));
  std::vector<PetscInt> rows(end - begin);
  std::iota(rows.begin(), rows.end(), begin);
  const auto numbers = [&](Vec v) {
    const PetscScalar *data;
    PS_PETSC(VecGetArrayRead(v, &data));
    std::vector<double> copy(data, data + rows.size());
    PS_PETSC(VecRestoreArrayRead(v, &data));
    return copy;
  };
  solver.connect(rows, mpi_count(rows.size()));
  solver.set_start(numbers(x));
  std::vector<double> values(rows.size()), common;
  const auto report = solver.solve(numbers(b), false, {}, limits, values, common);
  PetscScalar *data;
  PS_PETSC(VecGetArray(x, &data));
  std::copy(values.begin(), values.end(), data);
  PS_PETSC(VecRestoreArray(x, &data));
  return report;
}
double norm_of(Vec v, NormType type = NORM_2) {
  double value;
  PS_PETSC(VecNorm(v, type, &value));
  return value;
}
void check_solutions(int n, bool body, const NodeSolver::Shape &shape, int levels, int most_iterations, double factor = 1) {
  int rank, size;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  MPI_Comm_size(PETSC_COMM_WORLD, &size);
  const auto p = box(n, body, factor);
  const int rows = p.matrix.rows();
  // An uneven distribution, in which a rank may have no row.
  const auto first = [&](int r) { return static_cast<int>(std::int64_t(r) * r * rows / size / size); };
  const int begin = first(rank), end = first(rank + 1);
  Mat a = matrix_of(p.matrix, begin, end), block = body ? matrix_of(p.block, begin, end) : a;
  NodeSolver solver(a, block, {p.points.begin() + begin, p.points.begin() + end}, {}, shape);
  check(solver.sizes().front() == rows && static_cast<int>(solver.sizes().size()) >= levels, "levels of the solver");
  check(solver.single_precision() == (factor < 1e6), "precision of the multigrid");
  Vec exact, b, x, r;
  PS_PETSC(MatCreateVecs(a, &exact, &b));
  PS_PETSC(VecDuplicate(exact, &x));
  PS_PETSC(VecDuplicate(exact, &r));
  for (int i = begin; i < end; ++i) {
    auto rng = Random::initial_count(3, i);
    PS_PETSC(VecSetValue(exact, i, std::sin(.3 * p.points[i][0]) + .1 * rng.uniform(), INSERT_VALUES));
  }
  PS_PETSC(VecAssemblyBegin(exact));
  PS_PETSC(VecAssemblyEnd(exact));
  PS_PETSC(MatMult(a, exact, b));
  const double load = norm_of(b);
  const auto true_residual = [&] {
    PS_PETSC(MatMult(a, x, r));
    PS_PETSC(VecAXPY(r, -1, b));
    return norm_of(r);
  };
  // The size of the values must not matter, down to those of a few particles.
  for (const double scale : {1., 1e-9}) {
    PS_PETSC(VecScale(b, scale));
    PS_PETSC(VecScale(exact, scale));
    for (const double limit : {1e-3, 1e-8, 1e-12}) {
      PS_PETSC(VecSet(x, 0));
      const auto report = solve(solver, b, x, {limit, 0, 100});
      const double residual = true_residual();
      check(std::abs(report.load - scale * load) < 1e-12 * scale * load, "norm of the right-hand side");
      check(residual <= 1.01 * limit * scale * load && std::abs(report.residual - residual) < 1e-14 * scale * load,
            "residual of a solution at the limit " + std::to_string(limit));
      check(report.iterations > 0 && report.iterations <= most_iterations,
            "number of iterations, " + std::to_string(report.iterations));
      PS_PETSC(VecAXPY(x, -1, exact));
      check(norm_of(x, NORM_INFINITY) < 1e4 * factor * limit * scale, "error of a solution");
    }
  }
  // An initial guess within the limits stays as it is, bit for bit; a close one takes fewer iterations.
  PS_PETSC(VecCopy(exact, x));
  check(solve(solver, b, x, {1e-10, 0, 100}).iterations == 0, "iterations from the solution");
  PetscBool equal;
  PS_PETSC(VecEqual(x, exact, &equal));
  check(equal, "the solver changed the solution");
  PS_PETSC(VecScale(x, 1 + 1e-6));
  const int close = solve(solver, b, x, {1e-10, 0, 100}).iterations;
  PS_PETSC(VecSet(x, 0));
  const int far = solve(solver, b, x, {1e-10, 0, 100}).iterations;
  check(close < far, "a close initial guess does not help");
  // Two solves of the same problem agree to the last bit.
  PS_PETSC(VecCopy(x, r));
  PS_PETSC(VecSet(x, 0));
  solve(solver, b, x, {1e-10, 0, 100});
  PS_PETSC(VecEqual(x, r, &equal));
  check(equal, "a repeated solve differs");
  // The absolute limit, and a right-hand side of zeros.
  PS_PETSC(VecSet(x, 0));
  const auto coarse = solve(solver, b, x, {0, 1e-2 * 1e-9 * load, 100});
  check(coarse.residual <= 1.01e-11 * load && coarse.iterations < far, "absolute limit");
  PS_PETSC(VecSet(b, 0));
  check(solve(solver, b, x, {1e-8, 1e-13 * load, 100}).residual <= 1.01e-13 * load, "right-hand side of zeros");
  bool stopped = false;
  PS_PETSC(MatMult(a, exact, b));
  PS_PETSC(VecSet(x, 0));
  if (size == 1) { // an error of one rank ends the program, so the others must not wait for it
    try {
      solve(solver, b, x, {1e-10, 0, 1});
    } catch (const std::exception &) {
      stopped = true;
    }
    check(stopped, "a solver that has not converged goes on");
  }
  if (factor > 1) {
    // The potential is the same in all of a body that conducts well. It has to come out right although an error
    // of it costs next to no energy. The limit is what the rounding of the load allows.
    for (int i = begin; i < end; ++i) {
      const auto [low, high] = std::minmax({p.points[i][0], p.points[i][1], p.points[i][2]});
      const bool inside = low >= n / 4 && high <= n / 2;
      PS_PETSC(VecSetValue(exact, i, inside ? .7 : std::sin(.3 * p.points[i][0]), INSERT_VALUES));
    }
    PS_PETSC(VecAssemblyBegin(exact));
    PS_PETSC(VecAssemblyEnd(exact));
    PS_PETSC(MatMult(a, exact, b));
    PS_PETSC(VecSet(x, 0));
    solve(solver, b, x, {1e-14 * factor, 0, 100});
    PS_PETSC(VecAXPY(x, -1, exact));
    const double error = norm_of(x, NORM_INFINITY);
    check(error < 1e-17 * factor * norm_of(b), "potential of a body of high conductivity, wrong by " + std::to_string(error));
  }
  for (Vec *v : {&exact, &b, &x, &r}) PS_PETSC(VecDestroy(v));
  if (body) PS_PETSC(MatDestroy(&block));
  PS_PETSC(MatDestroy(&a));
  if (rank == 0) {
    std::cout << "PASS node_solver ranks=" << solver.ranks() << '/' << size << " iterations=" << far << " rows=";
    for (int s : solver.sizes()) std::cout << s << ' ';
    std::cout << '\n';
  }
}
// Matrices with levels that a multigrid for cells of about the same width in all directions does not find.
void check_special() {
  int rank, size;
  MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
  MPI_Comm_size(PETSC_COMM_WORLD, &size);
  struct Result {
    int iterations;
    std::vector<int> sizes;
    bool single;
  };
  const auto solve_with = [&](Mat a, const std::vector<V3> &points, double limit, const std::function<double(PetscInt)> &load,
                              int most = 2000) {
    NodeSolver solver(a, a, points, {}, {200, most});
    check(solver.amplification() >= 1, "amplification of a residual with a unit diagonal");
    Vec b, x, r;
    PS_PETSC(MatCreateVecs(a, &x, &b));
    PS_PETSC(VecDuplicate(b, &r));
    PetscInt begin, end;
    PS_PETSC(VecGetOwnershipRange(b, &begin, &end));
    for (PetscInt i = begin; i < end; ++i) PS_PETSC(VecSetValue(b, i, load(i), INSERT_VALUES));
    PS_PETSC(VecAssemblyBegin(b));
    PS_PETSC(VecAssemblyEnd(b));
    PS_PETSC(VecSet(x, 0));
    const auto report = solve(solver, b, x, {limit, 0, 100});
    PS_PETSC(MatMult(a, x, r));
    PS_PETSC(VecAXPY(r, -1, b));
    check(norm_of(r) <= 1.01 * limit * norm_of(b), "residual of a special matrix");
    for (Vec *v : {&b, &x, &r}) PS_PETSC(VecDestroy(v));
    return Result{report.iterations, solver.sizes(), solver.single_precision()};
  };
  // With numbers that single precision holds too, the first correction leaves no residual at all. Its
  // estimate is above the limit.
  const int rows = 5, first = rows * rank / size, last = rows * (rank + 1) / size;
  SparseRows diagonal;
  for (int i = 0; i < rows; ++i) {
    diagonal.column.push_back(i);
    diagonal.value.push_back(4);
    diagonal.offset.push_back(i + 1);
  }
  Mat a = matrix_of(diagonal, first, last);
  check(solve_with(a, std::vector<V3>(last - first), 1e-12, [](PetscInt i) { return i < 4 ? 2. : 0.; }).iterations == 1,
        "iterations with a diagonal matrix");
  const auto noise = [](PetscInt i) { return Random::initial_count(4, i).uniform() - .4; };
  PS_PETSC(MatDestroy(&a));
  // A row whose diagonal is much larger than its couplings needs no coarser level.
  auto p = box(12, false);
  const int n = p.matrix.rows();
  for (int i = 0; i < n; ++i)
    for (int k = p.matrix.offset[i]; k < p.matrix.offset[i + 1]; ++k)
      if (p.matrix.column[k] == i) p.matrix.value[k] *= 20;
  const int begin = static_cast<int>(std::int64_t(n) * rank / size), end = static_cast<int>(std::int64_t(n) * (rank + 1) / size);
  a = matrix_of(p.matrix, begin, end);
  const std::vector<V3> points(p.points.begin() + begin, p.points.begin() + end);
  const auto plain = solve_with(a, points, 1e-10, noise);
  check(plain.iterations < 12 && plain.sizes == std::vector<int>{n, 0}, "a matrix that is nearly diagonal");
  PS_PETSC(MatDestroy(&a));
  // A body of high conductivity that has most of the coarsest level. Each unknown there takes a small part in
  // the constant that costs next to no energy.
  p = box(12, false);
  const auto inside = [&](int i) {
    const auto [low, high] = std::minmax({p.points[i][0], p.points[i][1], p.points[i][2]});
    return low >= 2 && high <= 9;
  };
  for (int i = 0; i < n; ++i) {
    double more = 0;
    for (int k = p.matrix.offset[i]; k < p.matrix.offset[i + 1]; ++k)
      if (p.matrix.column[k] != i && inside(i) && inside(p.matrix.column[k])) more -= p.matrix.value[k] *= 3e8;
    for (int k = p.matrix.offset[i]; k < p.matrix.offset[i + 1]; ++k)
      if (p.matrix.column[k] == i) p.matrix.value[k] += more;
  }
  a = matrix_of(p.matrix, begin, end);
  const auto large = solve_with(a, points, 1e-5, noise, 90000);
  check(large.sizes.back() > 100 && !large.single && large.iterations < 15,
        "a body with most of the coarsest level, " + std::to_string(large.iterations) + " iterations");
  PS_PETSC(MatDestroy(&a));
  // Groups of unknowns that next to nothing holds, and no coarser level that solves for them.
  SparseRows groups;
  const int members = 9, count = 60 * members;
  for (int i = 0; i < count; ++i) {
    for (int j = i / members * members; j < (i / members + 1) * members; ++j) {
      groups.column.push_back(j);
      groups.value.push_back(i == j ? members - 1 + 1e-8 : -1);
    }
    groups.offset.push_back(mpi_count(groups.column.size()));
  }
  const int from = count * rank / size, to = count * (rank + 1) / size;
  a = matrix_of(groups, from, to);
  const auto loose = solve_with(a, std::vector<V3>(to - from), 1e-6, noise);
  check(!loose.single && loose.iterations < 4, "groups that next to nothing holds");
  PS_PETSC(MatDestroy(&a));
  // Layers of flat cells on one electrode: every level has to be much smaller than the last one.
  for (const auto &[layers, height] : {std::make_pair(4, 1e-4), std::make_pair(8, 1e-2)}) {
    RawMesh raw;
    const int cells = 12;
    if (rank == 0) raw = make_slab(cells, 0, 1, false);
    for (auto &x : raw.points) {
      const double plane = std::round(x[2] * cells);
      x[2] = plane <= layers ? height * plane / layers : height + (1 - height) * (plane - layers) / (cells - layers);
    }
    const auto m = distribute(std::move(raw), PETSC_COMM_WORLD, {});
    Field field(m, 4);
    std::vector<V3> points(field.algebra_owned);
    PetscInt start, stop;
    PS_PETSC(MatGetOwnershipRange(field.system, &start, &stop));
    for (const auto &node : m.nodes)
      if (node.gid >= start && node.gid < stop) points[node.gid - start] = node.x;
    const auto layer = solve_with(field.system, points, 1e-10, noise);
    bool shrinks = true;
    for (std::size_t l = 1; l < layer.sizes.size(); ++l) shrinks = shrinks && layer.sizes[l] < .6 * layer.sizes[l - 1];
    check(layer.iterations < 20 && shrinks, "levels of a thin layer, " + std::to_string(layer.iterations) + " iterations");
  }
}
void check_sums() {
  MPI_Comm node;
  MPI_Comm_split_type(PETSC_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  for (const int group : {8, 3, 1}) { // of ranks that sum among themselves first
    NodeTeam team(node, group);
    for (int step = 0; step < 1000; ++step) {
      std::array<double, 3> v{1., team.rank() + .1 * step, 1. / (3 + team.rank())};
      std::array<double, 3> expected{double(team.size()), .5 * team.size() * (team.size() - 1) + .1 * step * team.size(), 0};
      for (int r = 0; r < team.size(); ++r) expected[2] += 1. / (3 + r);
      team.sum(v);
      for (int i = 0; i < 3; ++i) check(std::abs(v[i] - expected[i]) < 1e-12 * (1 + expected[i]), "sum over the team");
      auto root = v;
      MPI_Bcast(root.data(), 3, MPI_DOUBLE, 0, team.comm());
      check(std::memcmp(root.data(), v.data(), sizeof v) == 0, "ranks got different sums");
    }
  }
  MPI_Comm_free(&node);
}
} // namespace

int main(int argc, char **argv) {
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  try {
    check_kernels();
    check_levels();
    check_constant();
    check_sums();
    for (const bool vector : {true, false}) {
      allow_vector_kernels(vector);
      check_solutions(14, false, {200, 2000}, 3, 16);  // several levels, coarse ones on fewer ranks
      check_solutions(14, true, {200, 2000}, 3, 24);   // a body, coupled to more points than a slice takes
      check_solutions(9, true, {1000000, 40000}, 2, 24); // one rank solves
    }
    check_solutions(6, false, {1, 100000}, 1, 4); // solved with the inverse alone
    check_solutions(3, false, {1, 100000}, 1, 4); // fewer blocks of rows than ranks
    check_solutions(14, false, {200, 2000}, 3, 16, 1e4);  // a body of high conductivity
    check_solutions(14, false, {200, 2000}, 3, 16, 1e10); // beyond single precision
    check_special();
  } catch (const std::exception &e) {
    int rank;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(PETSC_COMM_WORLD, 1);
  }
  PetscFinalize();
  return 0;
}
