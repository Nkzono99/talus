#include "talus/node_solver.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <numeric>

namespace ps {
namespace {
int round_up(int count) { return (count + 15) / 16 * 16; }

// Consecutive parts of about the same total weight for some of the ranks, spread evenly over the team; the
// others get none. A part begins at a multiple of unit. Returns the first row of every rank, and the end.
// Only the first rank knows the weights.
std::vector<int> divide(const std::vector<double> &weight, int parts, int unit, const NodeTeam &team) {
  std::vector<int> first(team.size() + 1);
  if (team.rank() == 0) {
    const double total = std::accumulate(weight.begin(), weight.end(), 0.);
    const int rows = static_cast<int>(weight.size());
    double sum = 0;
    int row = 0;
    for (int rank = 0; rank < team.size(); ++rank) {
      first[rank] = row;
      const int done = static_cast<int>((std::int64_t(rank + 1) * parts + team.size() - 1) / team.size());
      while (row < rows) {
        const int end = std::min(rows, row + unit);
        const double next = std::accumulate(weight.begin() + row, weight.begin() + end, 0.);
        if (sum + .5 * next > total * done / parts) break;
        sum += next;
        row = end;
      }
    }
    first.back() = rows;
  }
  MPI_Bcast(first.data(), mpi_count(first.size()), MPI_INT, 0, team.comm());
  return first;
}
template <class T>
std::vector<T> hand_out(const std::vector<T> &whole, const std::vector<int> &first, const NodeTeam &team) {
  std::vector<int> count;
  for (std::size_t i = 1; i < first.size(); ++i) count.push_back(first[i] - first[i - 1]);
  std::vector<T> part(count[team.rank()]);
  const MpiRecord<T> type;
  MPI_Scatterv(whole.data(), count.data(), first.data(), type, part.data(), mpi_count(part.size()), type, 0, team.comm());
  return part;
}
// Each rank's part of the rows that the first rank has.
SparseRows hand_out(const SparseRows &whole, const std::vector<int> &first, const NodeTeam &team) {
  std::vector<int> length, entry(first.size());
  for (int i = 0; i < whole.rows(); ++i) length.push_back(whole.offset[i + 1] - whole.offset[i]);
  if (team.rank() == 0)
    for (std::size_t i = 0; i < first.size(); ++i) entry[i] = whole.offset[first[i]];
  MPI_Bcast(entry.data(), mpi_count(entry.size()), MPI_INT, 0, team.comm());
  SparseRows part;
  for (int n : hand_out(length, first, team)) part.offset.push_back(part.offset.back() + n);
  part.column = hand_out(whole.column, entry, team);
  part.value = hand_out(whole.value, entry, team);
  return part;
}
// Every row of the matrix on the first rank, none on the others.
SparseRows collect(Mat matrix, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  PetscInt n;
  PS_PETSC(MatGetSize(matrix, &n, nullptr));
  IS all;
  PS_PETSC(ISCreateStride(PETSC_COMM_SELF, rank == 0 ? n : 0, 0, 1, &all));
  Mat *part;
  PS_PETSC(MatCreateSubMatrices(matrix, 1, &all, &all, MAT_INITIAL_MATRIX, &part));
  SparseRows rows;
  for (PetscInt i = 0; rank == 0 && i < n; ++i) {
    PetscInt count;
    const PetscInt *column;
    const PetscScalar *value;
    PS_PETSC(MatGetRow(part[0], i, &count, &column, &value));
    for (PetscInt k = 0; k < count; ++k)
      if (value[k] != 0) {
        rows.column.push_back(static_cast<int>(column[k]));
        rows.value.push_back(value[k]);
      }
    PS_PETSC(MatRestoreRow(part[0], i, &count, &column, &value));
    rows.offset.push_back(mpi_count(rows.column.size()));
  }
  PS_PETSC(MatDestroySubMatrices(1, &part));
  PS_PETSC(ISDestroy(&all));
  return rows;
}
std::vector<V3> collect(const std::vector<V3> &points, MPI_Comm comm) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const int count = mpi_count(points.size());
  std::vector<int> counts(size), offsets(size + 1);
  MPI_Gather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  std::partial_sum(counts.begin(), counts.end(), offsets.begin() + 1);
  std::vector<V3> all(offsets.back());
  const MpiRecord<V3> type;
  MPI_Gatherv(points.data(), count, type, all.data(), counts.data(), offsets.data(), type, 0, comm);
  return all;
}
// Rows and columns in a new order.
SparseRows reordered(const SparseRows &a, const std::vector<int> &order) {
  std::vector<int> number(order.size());
  for (std::size_t i = 0; i < order.size(); ++i) number[order[i]] = static_cast<int>(i);
  SparseRows result;
  std::vector<std::pair<int, double>> row;
  for (int from : order) {
    row.clear();
    for (int k = a.offset[from]; k < a.offset[from + 1]; ++k) row.emplace_back(number[a.column[k]], a.value[k]);
    std::sort(row.begin(), row.end());
    for (const auto &[column, value] : row) {
      result.column.push_back(column);
      result.value.push_back(value);
    }
    result.offset.push_back(mpi_count(result.column.size()));
  }
  return result;
}
// The work of a row in the products with the matrix and in the updates of the vectors.
std::vector<double> work(const SparseRows &a) {
  std::vector<double> weight;
  for (int i = 0; i < a.rows(); ++i) weight.push_back(6 + a.offset[i + 1] - a.offset[i]);
  return weight;
}
// This rank's rows of the inverse of a symmetric positive definite matrix, by Gauss-Jordan elimination.
DenseRows invert(const SparseRows &a, const std::vector<int> &first, NodeTeam &team) {
  const int n = a.rows(), begin = first[team.rank()], rows = first[team.rank() + 1] - begin, stride = round_up(n);
  LineVector<double> part(static_cast<std::size_t>(rows) * stride);
  const auto row = [&](int i) { return part.data() + static_cast<std::size_t>(i) * stride; };
  for (int i = 0; i < rows; ++i)
    for (int k = a.offset[begin + i]; k < a.offset[begin + i + 1]; ++k) row(i)[a.column[k]] = a.value[k];
  double *common = team.allocate<double>(2 * static_cast<std::size_t>(stride));
  for (int k = 0; k < n; ++k) {
    double *pivot = common + k % 2 * stride; // a late rank may still be reading the last one
    const int mine = k - begin;
    if (mine >= 0 && mine < rows) {
      const double value = row(mine)[k];
      require(value > 0, "The multigrid preconditioner needs a positive definite matrix");
      row(mine)[k] = 1;
      for (int j = 0; j < stride; ++j) pivot[j] = row(mine)[j] /= value;
    }
    team.barrier();
    for (int i = 0; i < rows; ++i) {
      if (i == mine) continue;
      const double factor = row(i)[k];
      row(i)[k] = 0;
      subtract_multiple(factor, pivot, row(i), stride);
    }
  }
  DenseRows inverse;
  inverse.rows = rows;
  inverse.stride = stride;
  inverse.value.assign(part.begin(), part.end());
  return inverse;
}
} // namespace

struct NodeSolver::Level {
  int rows = 0;                             // of this rank, rounded up to a multiple of 16
  SlicedRows<float> matrix, prolongation;
  SlicedRows<float> restriction;            // of the rows that this rank has on the next level
  SharedVector<float> change;               // changes of the correction, for the products with the matrix
  SharedVector<float> residual, coarse;     // for the restriction, and of the next level for the prolongation
  float start = 0, keep = 0, gain = 0;      // of the two steps of the smoother
};

NodeSolver::NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points, const Shape &shape) {
  PS_PETSC(PetscObjectGetComm(reinterpret_cast<PetscObject>(matrix), &comm_));
  int rank, size;
  MPI_Comm_rank(comm_, &rank);
  MPI_Comm_size(comm_, &size);
  const auto workers = [&](double entries, int most) {
    return std::max(1, static_cast<int>(std::min<double>(most, entries / shape.least)));
  };
  // The team: ranks of the first node, spread evenly over it.
  MatInfo info;
  PS_PETSC(MatGetInfo(matrix, MAT_GLOBAL_SUM, &info));
  MPI_Comm node, solving;
  MPI_Comm_split_type(comm_, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
  int first = rank, place, cores;
  MPI_Bcast(&first, 1, MPI_INT, 0, node);
  MPI_Comm_rank(node, &place);
  MPI_Comm_size(node, &cores);
  const std::int64_t wanted = workers(info.nz_used, cores);
  const bool solves = first == 0 && (place * wanted + cores - 1) / cores < ((place + 1) * wanted + cores - 1) / cores;
  MPI_Comm_split(node, solves ? 0 : MPI_UNDEFINED, place, &solving);
  if (solves) {
    team_ = std::make_unique<NodeTeam>(solving);
    ranks_ = team_->size();
    MPI_Comm_free(&solving);
  }
  MPI_Comm_free(&node);
  MPI_Bcast(&ranks_, 1, MPI_INT, 0, comm_);
  alone_ = ranks_ == size;

  // The first rank builds everything and hands out the parts.
  const auto order = curve_order(collect(points, comm_));
  auto whole = collect(matrix, comm_);
  SparseRows other;
  if (preconditioned != matrix) other = collect(preconditioned, comm_);
  GridHierarchy hierarchy;
  if (rank == 0) {
    whole = reordered(whole, order);
    const int coarsest = static_cast<int>(std::sqrt(double(shape.most) * ranks_));
    hierarchy = build_hierarchy(preconditioned == matrix ? whole : reordered(other, order), coarsest);
    for (const auto &level : hierarchy.levels) sizes_.push_back(level.matrix.rows());
    sizes_.push_back(hierarchy.coarsest.rows());
  }
  int depth = static_cast<int>(sizes_.size());
  MPI_Bcast(&depth, 1, MPI_INT, 0, comm_);
  sizes_.resize(depth);
  MPI_Bcast(sizes_.data(), depth, MPI_INT, 0, comm_);

  std::vector<PetscInt> mine; // the rows of the matrix that this rank solves for
  if (team_) {
    auto &team = *team_;
    const int me = team.rank();
    const auto rows_in = [&](const std::vector<int> &division) { return division[me + 1] - division[me]; };
    hierarchy.levels.resize(depth - 1);
    std::vector<std::vector<int>> division; // of the rows of the levels
    for (const auto &level : hierarchy.levels) {
      double entries = static_cast<double>(level.matrix.column.size());
      MPI_Bcast(&entries, 1, MPI_DOUBLE, 0, team.comm());
      division.push_back(divide(work(level.matrix), division.empty() ? team.size() : workers(entries, team.size()), 1, team));
    }
    const std::vector<double> even(me == 0 ? sizes_.back() : 0, 1.);
    const int solvers = depth > 1 ? workers(double(sizes_.back()) * sizes_.back(), team.size()) : team.size();
    const auto right = divide(even, solvers, 16, team);
    division.push_back(depth > 1 ? divide(even, solvers, 1, team) : right);

    rows_ = round_up(rows_in(division[0]));
    auto part = hand_out(whole, division[0], team);
    common_ = SharedVector<double>(team, division[0], part.column, 2);
    matrix_ = SlicedRows<double>(part);
    for (auto *v : {&b_, &r_, &z_, &w_, &scale_}) v->assign(rows_, 0);
    correction_.assign(rows_, 0);
    const auto scale = hand_out(hierarchy.scale, division[0], team);
    std::copy(scale.begin(), scale.end(), scale_.begin());
    const auto owned = hand_out(order, division[0], team);
    mine.assign(owned.begin(), owned.end());

    for (int l = 0; l + 1 < depth; ++l) {
      const auto &from = hierarchy.levels[l];
      Level level;
      level.rows = round_up(rows_in(division[l]));
      part = hand_out(from.matrix, division[l], team);
      level.change = SharedVector<float>(team, division[l], part.column, 5);
      level.matrix = SlicedRows<float>(part);
      part = hand_out(from.prolongation, division[l], team);
      level.coarse = SharedVector<float>(team, division[l + 1], part.column, 1);
      level.prolongation = SlicedRows<float>(part);
      part = hand_out(me == 0 ? transposed(from.prolongation, sizes_[l + 1]) : SparseRows(),
                      l + 2 < depth ? division[l + 1] : right, team);
      level.residual = SharedVector<float>(team, division[l], part.column, 1);
      level.restriction = SlicedRows<float>(part);
      double eigenvalue = from.largest_eigenvalue;
      MPI_Bcast(&eigenvalue, 1, MPI_DOUBLE, 0, team.comm());
      // Chebyshev iteration of the first kind for the eigenvalues from 0.1 to 1.1 of the largest.
      const double center = .6 * eigenvalue, radius = .5 * eigenvalue;
      const double second = 1 / (2 * center / radius - radius / center);
      level.start = static_cast<float>(1 / center);
      level.keep = static_cast<float>(second * radius / center);
      level.gain = static_cast<float>(2 * second / radius);
      levels_.push_back(std::move(level));
    }

    MPI_Comm part_of_team;
    const bool member = rows_in(right) > 0 || rows_in(division.back()) > 0;
    MPI_Comm_split(team.comm(), member ? 0 : MPI_UNDEFINED, me, &part_of_team);
    auto &coarsest = hierarchy.coarsest;
    int entries = mpi_count(coarsest.column.size());
    MPI_Bcast(&entries, 1, MPI_INT, 0, team.comm());
    coarsest.offset.resize(sizes_.back() + 1);
    coarsest.column.resize(entries);
    coarsest.value.resize(entries);
    MPI_Bcast(coarsest.offset.data(), sizes_.back() + 1, MPI_INT, 0, team.comm());
    MPI_Bcast(coarsest.column.data(), entries, MPI_INT, 0, team.comm());
    MPI_Bcast(coarsest.value.data(), entries, MPI_DOUBLE, 0, team.comm());
    if (member) {
      bottom_ = std::make_unique<NodeTeam>(part_of_team);
      MPI_Comm_free(&part_of_team);
      std::vector<int> first(bottom_->size() + 1, sizes_.back());
      MPI_Allgather(&division.back()[me], 1, MPI_INT, first.data(), 1, MPI_INT, bottom_->comm());
      inverse_ = invert(coarsest, first, *bottom_);
      right_ = bottom_->allocate<float>(inverse_.stride);
      right_begin_ = right[me];
      std::fill(right_ + right_begin_, right_ + right_begin_ + round_up(rows_in(right)), 0.f);
      bottom_->barrier();
    }
  }
  const auto count = static_cast<PetscInt>(mine.size());
  PS_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF, 1, count, b_.data(), &b_part_));
  PS_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF, 1, count, team_ ? common_.own(1) : nullptr, &x_part_));
  IS rows;
  PS_PETSC(ISCreateGeneral(PETSC_COMM_SELF, count, mine.data(), PETSC_COPY_VALUES, &rows));
  Vec like;
  PS_PETSC(MatCreateVecs(matrix, &like, nullptr));
  PS_PETSC(VecScatterCreate(like, rows, b_part_, nullptr, &hand_in_));
  PS_PETSC(VecDestroy(&like));
  PS_PETSC(ISDestroy(&rows));
}
NodeSolver::~NodeSolver() {
  VecScatterDestroy(&hand_in_);
  VecDestroy(&b_part_);
  VecDestroy(&x_part_);
}
NodeSolver::Report NodeSolver::solve(Vec b, Vec x, const Limits &limits) {
  PS_PETSC(VecScatterBegin(hand_in_, b, b_part_, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(hand_in_, b, b_part_, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterBegin(hand_in_, x, x_part_, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(hand_in_, x, x_part_, INSERT_VALUES, SCATTER_FORWARD));
  Report report;
  if (team_) report = iterate(limits);
  PS_PETSC(VecScatterBegin(hand_in_, x_part_, x, INSERT_VALUES, SCATTER_REVERSE));
  PS_PETSC(VecScatterEnd(hand_in_, x_part_, x, INSERT_VALUES, SCATTER_REVERSE));
  if (!alone_) {
    const MpiRecord<Report> type;
    MPI_Bcast(&report, 1, type, 0, comm_);
  }
  return report;
}
NodeSolver::Report NodeSolver::iterate(const Limits &limits) {
  auto &team = *team_;
  const int n = rows_;
  double *p = common_.own(0), *x = common_.own(1), *r = r_.data(), *z = z_.data(), *w = w_.data();
  Report report;
  const auto find_residual = [&] {
    common_.exchange(1);
    multiply(matrix_, common_.data(1), w);
    for (int i = 0; i < n; ++i) r[i] = b_[i] - w[i];
    std::array<double, 2> squares{dot_product(r, r, n), dot_product(b_.data(), b_.data(), n)};
    team.sum(squares);
    report.residual = std::sqrt(squares[0]);
    report.load = std::sqrt(squares[1]);
  };
  find_residual();
  const double limit = std::max(limits.relative * report.load, limits.absolute);
  double size = report.residual, step = 0, last = 0; // size: of the residual
  for (; size > limit; ++report.iterations) {
    require(report.iterations < limits.iterations,
            "The Poisson solver has not converged in " + std::to_string(limits.iterations) + " iterations");
    precondition(size);
    // The direction is made conjugate to the last one with the residuals of both steps, because in
    // single precision the preconditioner is not exactly the same linear operator every time.
    std::array<double, 3> dots{dot_product(r, z, n), dot_product(w, z, n), dot_product(r, r, n)};
    team.sum(dots);
    const double turn = report.iterations ? -step * dots[1] / last : 0;
    last = dots[0];
    for (int i = 0; i < n; ++i) p[i] = z[i] + turn * p[i];
    common_.exchange(0);
    multiply(matrix_, common_.data(0), w);
    std::array<double, 3> products{dot_product(p, w, n), dot_product(r, w, n), dot_product(w, w, n)};
    team.sum(products);
    require(is_finite(products[0]) && products[0] > 0 && last > 0, "The Poisson matrix is not positive definite");
    step = last / products[0];
    for (int i = 0; i < n; ++i) {
      x[i] += step * p[i];
      r[i] -= step * w[i];
    }
    // The next residual, without another sum. To more than half of the digits this is not an estimate.
    size = std::sqrt(std::max(1e-14 * dots[2], dots[2] - 2 * step * products[1] + step * step * products[2]));
  }
  find_residual();
  return report;
}
// z = M r. The multigrid works in single precision on the scaled residual; size keeps its values near one.
void NodeSolver::precondition(double size) {
  float *right = levels_.empty() ? right_ + right_begin_ : levels_[0].residual.own();
  for (int i = 0; i < rows_; ++i) right[i] = static_cast<float>(scale_[i] * r_[i] / size);
  if (levels_.empty()) solve_coarsest(correction_.data());
  else cycle(0, correction_.data());
  for (int i = 0; i < rows_; ++i) z_[i] = scale_[i] * size * correction_[i];
}
// The correction for the residual of a level by a V cycle, with two steps of smoothing before and after.
void NodeSolver::cycle(std::size_t l, float *correction) {
  auto &level = levels_[l];
  const int n = level.rows;
  float *r = level.residual.own();
  // Brings the residual up to date with a change of the correction.
  const auto subtract = [&](int use) {
    level.change.exchange(use);
    subtract_product(level.matrix, level.change.data(use), r);
  };
  // Leaves the second change, use + 1, to be subtracted.
  const auto smooth = [&](int use) {
    float *first = level.change.own(use), *second = level.change.own(use + 1);
    for (int i = 0; i < n; ++i) {
      first[i] = level.start * r[i];
      correction[i] += first[i];
    }
    subtract(use);
    for (int i = 0; i < n; ++i) {
      second[i] = level.keep * first[i] + level.gain * r[i];
      correction[i] += second[i];
    }
  };
  std::fill(correction, correction + n, 0.f);
  smooth(0);
  subtract(1);
  level.residual.exchange();
  if (l + 1 < levels_.size()) {
    multiply(level.restriction, level.residual.data(), levels_[l + 1].residual.own());
    cycle(l + 1, level.coarse.own());
  } else {
    if (bottom_) multiply(level.restriction, level.residual.data(), right_ + right_begin_);
    solve_coarsest(level.coarse.own());
  }
  level.coarse.exchange();
  float *change = level.change.own(2);
  multiply(level.prolongation, level.coarse.data(), change);
  for (int i = 0; i < n; ++i) correction[i] += change[i];
  subtract(2);
  smooth(3);
}
void NodeSolver::solve_coarsest(float *solution) {
  if (!bottom_) return;
  bottom_->barrier();
  multiply(inverse_, right_, solution);
}
} // namespace ps
