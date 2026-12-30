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
DenseRows<double> invert(const SparseRows &a, const std::vector<int> &first, NodeTeam &team) {
  const int n = a.rows(), begin = first[team.rank()], rows = first[team.rank() + 1] - begin, stride = round_up(n);
  DenseRows<double> inverse;
  inverse.rows = rows;
  inverse.stride = stride;
  inverse.value.resize(static_cast<std::size_t>(rows) * stride);
  const auto row = [&](int i) { return inverse.value.data() + static_cast<std::size_t>(i) * stride; };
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
  return inverse;
}
// How the team divides the levels, and the inverse of the matrix of the coarsest level. Some of the ranks
// have parts of the inverse, by whole rows, and of the right-hand side, by whole cache lines. All of them read
// the whole right-hand side.
struct Division {
  std::vector<std::vector<int>> levels; // the first row of every rank, and the end; of the solution on the coarsest
  std::vector<int> right;
  std::unique_ptr<NodeTeam> bottom; // null on the other ranks
  DenseRows<double> inverse;
};
} // namespace

// z = M r, with a symmetric positive definite M that is close to the inverse of the matrix.
struct NodeSolver::Preconditioner {
  virtual ~Preconditioner() = default;
  // size: the norm of r. It keeps the numbers inside near one. Collective for the team.
  virtual void apply(const LineVector<double> &r, double size, LineVector<double> &z) = 0;
};
// A V cycle of the multigrid on the scaled residual, in numbers of type T.
template <class T> struct NodeSolver::Multigrid : Preconditioner {
  struct Level {
    int rows = 0;                         // of this rank, rounded up to a multiple of 16
    SlicedRows<T> matrix, prolongation;
    SlicedRows<T> restriction;            // of the rows that this rank has on the next level
    SharedVector<T> change;               // changes of the correction, for the products with the matrix
    SharedVector<T> residual, coarse;     // for the restriction, and of the next level for the prolongation
    T start = 0, keep = 0, gain = 0;      // of the two steps of the smoother
  };
  LineVector<double> scale;
  LineVector<T> correction;
  std::vector<Level> levels;
  std::unique_ptr<NodeTeam> bottom;
  DenseRows<T> inverse;
  T *right = nullptr; // of the coarsest level, common to the ranks of bottom
  int right_begin = 0;

  Multigrid(NodeTeam &team, const GridHierarchy &hierarchy, Division division);
  void apply(const LineVector<double> &r, double size, LineVector<double> &z) override;
  void cycle(std::size_t level, T *correction);
  void solve_coarsest(T *solution);
};

NodeSolver::NodeSolver(Mat matrix, Mat preconditioned, const std::vector<V3> &points,
                       const std::vector<PetscInt> &common, const Shape &shape)
    : followed_(common) {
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
  const auto node = team_of_node(comm_);
  MPI_Comm solving;
  int first = rank;
  MPI_Bcast(&first, 1, MPI_INT, 0, node->comm());
  const int place = node->rank(), cores = node->size();
  const std::int64_t wanted = workers(info.nz_used, cores);
  const bool solves = first == 0 && (place * wanted + cores - 1) / cores < ((place + 1) * wanted + cores - 1) / cores;
  MPI_Comm_split(node->comm(), solves ? 0 : MPI_UNDEFINED, place, &solving);
  if (solves) {
    team_ = std::make_unique<NodeTeam>(solving);
    ranks_ = team_->size();
    MPI_Comm_free(&solving);
  }
  MPI_Bcast(&ranks_, 1, MPI_INT, 0, comm_);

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

  if (team_) {
    auto &team = *team_;
    const int me = team.rank();
    hierarchy.levels.resize(depth - 1);
    Division division;
    for (const auto &level : hierarchy.levels) {
      double entries = static_cast<double>(level.matrix.column.size());
      MPI_Bcast(&entries, 1, MPI_DOUBLE, 0, team.comm());
      const int parts = division.levels.empty() ? team.size() : workers(entries, team.size());
      division.levels.push_back(divide(work(level.matrix), parts, 1, team));
    }
    const std::vector<double> even(me == 0 ? sizes_.back() : 0, 1.);
    const int solvers = depth > 1 ? workers(double(sizes_.back()) * sizes_.back(), team.size()) : team.size();
    division.right = divide(even, solvers, 16, team);
    division.levels.push_back(depth > 1 ? divide(even, solvers, 1, team) : division.right);

    const auto &finest = division.levels[0];
    rows_ = round_up(finest[me + 1] - finest[me]);
    auto part = hand_out(whole, finest, team);
    common_ = SharedVector<double>(team, finest, part.column, 2);
    matrix_ = SlicedRows<double>(part);
    for (auto *v : {&b_, &r_, &z_, &w_, &constant_}) v->assign(rows_, 0);
    free_.assign(rows_, 1);
    const auto owned = hand_out(order, finest, team);
    mine_.assign(owned.begin(), owned.end());
    if (!followed_.empty()) followed_values_ = team.allocate<double>(followed_.size());
    for (std::size_t k = 0; k < followed_.size(); ++k) {
      const auto at = std::find(mine_.begin(), mine_.end(), followed_[k]);
      if (at != mine_.end()) followed_here_.push_back({mpi_count(k), static_cast<int>(at - mine_.begin())});
    }

    auto &coarsest = hierarchy.coarsest;
    int entries = mpi_count(coarsest.column.size());
    MPI_Bcast(&entries, 1, MPI_INT, 0, team.comm());
    coarsest.offset.resize(sizes_.back() + 1);
    coarsest.column.resize(entries);
    coarsest.value.resize(entries);
    MPI_Bcast(coarsest.offset.data(), sizes_.back() + 1, MPI_INT, 0, team.comm());
    MPI_Bcast(coarsest.column.data(), entries, MPI_INT, 0, team.comm());
    MPI_Bcast(coarsest.value.data(), entries, MPI_DOUBLE, 0, team.comm());
    const auto &last = division.levels.back();
    const bool member = division.right[me + 1] > division.right[me] || last[me + 1] > last[me];
    MPI_Comm part_of_team;
    MPI_Comm_split(team.comm(), member ? 0 : MPI_UNDEFINED, me, &part_of_team);
    // The largest sum over a row of the inverse bounds what it does to any residual, also to one that all
    // unknowns of a large body share. It is at least 1 with a unit diagonal, and the level may have no row.
    double largest = 1;
    if (member) {
      division.bottom = std::make_unique<NodeTeam>(part_of_team);
      MPI_Comm_free(&part_of_team);
      std::vector<int> first(division.bottom->size() + 1, sizes_.back());
      MPI_Allgather(&last[me], 1, MPI_INT, first.data(), 1, MPI_INT, division.bottom->comm());
      division.inverse = invert(coarsest, first, *division.bottom);
      const auto *row = division.inverse.value.data();
      const auto add = [](double sum, double v) { return sum + std::abs(v); };
      for (int i = 0; i < division.inverse.rows; ++i, row += division.inverse.stride)
        largest = std::max(largest, std::accumulate(row, row + sizes_.back(), 0., add));
    }
    MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_DOUBLE, MPI_MAX, team.comm());
    amplification_ = hierarchy.growth * largest;
    MPI_Bcast(&amplification_, 1, MPI_DOUBLE, 0, team.comm());
    single_ = amplification_ <= shape.amplification;
    if (single_) preconditioner_ = std::make_unique<Multigrid<float>>(team, hierarchy, std::move(division));
    else preconditioner_ = std::make_unique<Multigrid<double>>(team, hierarchy, std::move(division));
  }
  MPI_Bcast(&amplification_, 1, MPI_DOUBLE, 0, comm_);
  single_ = amplification_ <= shape.amplification;
  exchange_ = std::make_unique<RowExchange>(comm_, sizes_.front(), mine_, 3 + mpi_count(followed_.size()));
}
NodeSolver::~NodeSolver() = default;
void NodeSolver::connect(const std::vector<PetscInt> &rows, int often) {
  exchange_->connect(rows, often);
}
// The sums of the shares, on the ranks that solve.
void NodeSolver::collect_shares(const std::vector<double> &shares, bool all, double *sums) {
  exchange_->give(shares.data(), all);
  if (team_) exchange_->add(sums);
}
void NodeSolver::set_constant(const std::vector<double> &shares, const std::vector<double> &fixed) {
  collect_shares(fixed, true, free_.data());
  for (auto &v : free_) v = v == 0;
  exchange_->pass();
  collect_shares(shares, true, constant_.data());
  exchange_->pass();
}
void NodeSolver::set_start(const std::vector<double> &shares) {
  collect_shares(shares, true, team_ ? common_.own(1) : nullptr);
  exchange_->pass();
}
NodeSolver::Report NodeSolver::solve(const std::vector<double> &shares, bool all, const std::vector<double> &charges,
                                     const Limits &limits, std::vector<double> &values, std::vector<double> &common) {
  collect_shares(shares, all, b_.data());
  std::vector<double> heading(3 + followed_.size());
  if (team_) {
    for (const auto &f : followed_here_) b_[f.row] += charges[f.number];
    for (int i = 0; i < rows_; ++i) b_[i] = constant_[i] + free_[i] * b_[i];
    const auto report = iterate(limits);
    heading = {static_cast<double>(report.iterations), report.residual, report.load};
    heading.insert(heading.end(), followed_values_, followed_values_ + followed_.size());
    exchange_->hand_out(common_.own(1), heading.data());
  }
  exchange_->take(values.data(), heading.data());
  common.assign(heading.begin() + 3, heading.end());
  return {static_cast<int>(heading[0]), heading[1], heading[2]};
}
void NodeSolver::precondition(const std::vector<double> &shares, std::vector<double> &values) {
  collect_shares(shares, true, b_.data());
  std::vector<double> heading(3 + followed_.size());
  if (team_) {
    std::array<double, 1> square{dot_product(b_.data(), b_.data(), rows_)};
    team_->sum(square);
    double *x = common_.own(1);
    if (square[0] > 0) {
      preconditioner_->apply(b_, std::sqrt(square[0]), z_);
      std::copy_n(z_.data(), rows_, x);
    } else std::fill_n(x, rows_, 0.);
    exchange_->hand_out(x, heading.data());
  }
  exchange_->take(values.data(), heading.data());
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
            "The Poisson solver has not converged in " + std::to_string(limits.iterations) +
                " iterations. With -shared_memory_solver false PETSc solves");
    preconditioner_->apply(r_, size, z_);
    // The direction is made conjugate to the last one with the residuals of both steps, because in
    // single precision the preconditioner is not exactly the same linear operator every time.
    std::array<double, 3> dots{dot_product(r, z, n), dot_product(w, z, n), dot_product(r, r, n)};
    team.sum(dots);
    if (std::sqrt(dots[2]) <= limit) break; // the residual is below its estimate
    require(dots[0] > 0, "The multigrid preconditioner of the Poisson matrix is not positive definite. "
                         "With -shared_memory_solver false PETSc solves");
    const double turn = report.iterations ? -step * dots[1] / last : 0;
    last = dots[0];
    for (int i = 0; i < n; ++i) p[i] = z[i] + turn * p[i];
    common_.exchange(0);
    multiply(matrix_, common_.data(0), w);
    std::array<double, 3> products{dot_product(p, w, n), dot_product(r, w, n), dot_product(w, w, n)};
    team.sum(products);
    require(is_finite(products[0]) && products[0] > 0, "The Poisson matrix is not positive definite");
    step = last / products[0];
    for (int i = 0; i < n; ++i) {
      x[i] += step * p[i];
      r[i] -= step * w[i];
    }
    // The next residual, without another sum. To more than half of the digits this is not an estimate.
    size = std::sqrt(std::max(1e-14 * dots[2], dots[2] - 2 * step * products[1] + step * step * products[2]));
  }
  for (const auto &f : followed_here_) followed_values_[f.number] = x[f.row];
  find_residual(); // its sum also lets the others see these values
  return report;
}

template <class T>
NodeSolver::Multigrid<T>::Multigrid(NodeTeam &team, const GridHierarchy &hierarchy, Division division)
    : bottom(std::move(division.bottom)) {
  const int me = team.rank(), depth = static_cast<int>(division.levels.size());
  const auto rows_in = [&](const std::vector<int> &first) { return first[me + 1] - first[me]; };
  scale = LineVector<double>(round_up(rows_in(division.levels[0])));
  correction.resize(scale.size());
  const auto own_scale = hand_out(hierarchy.scale, division.levels[0], team);
  std::copy(own_scale.begin(), own_scale.end(), scale.begin());
  for (int l = 0; l + 1 < depth; ++l) {
    const auto &from = hierarchy.levels[l];
    const auto &rows = division.levels[l], &next = division.levels[l + 1];
    Level level;
    level.rows = round_up(rows_in(rows));
    auto part = hand_out(from.matrix, rows, team);
    level.change = SharedVector<T>(team, rows, part.column, 5);
    level.matrix = SlicedRows<T>(part);
    part = hand_out(from.prolongation, rows, team);
    level.coarse = SharedVector<T>(team, next, part.column, 1);
    level.prolongation = SlicedRows<T>(part);
    part = hand_out(me == 0 ? transposed(from.prolongation, next.back()) : SparseRows(), l + 2 < depth ? next : division.right, team);
    level.residual = SharedVector<T>(team, rows, part.column, 1);
    level.restriction = SlicedRows<T>(part);
    double eigenvalue = from.largest_eigenvalue;
    MPI_Bcast(&eigenvalue, 1, MPI_DOUBLE, 0, team.comm());
    // Chebyshev iteration of the first kind for the eigenvalues from 0.1 to 1.1 of the largest.
    const double center = .6 * eigenvalue, radius = .5 * eigenvalue;
    const double second = 1 / (2 * center / radius - radius / center);
    level.start = static_cast<T>(1 / center);
    level.keep = static_cast<T>(second * radius / center);
    level.gain = static_cast<T>(2 * second / radius);
    levels.push_back(std::move(level));
  }
  if (!bottom) return;
  inverse.rows = division.inverse.rows;
  inverse.stride = division.inverse.stride;
  inverse.value.assign(division.inverse.value.begin(), division.inverse.value.end());
  right = bottom->allocate<T>(inverse.stride);
  right_begin = division.right[me];
  std::fill(right + right_begin, right + right_begin + round_up(rows_in(division.right)), T(0));
  bottom->barrier();
}
template <class T>
void NodeSolver::Multigrid<T>::apply(const LineVector<double> &r, double size, LineVector<double> &z) {
  const int n = static_cast<int>(scale.size());
  T *to = levels.empty() ? right + right_begin : levels[0].residual.own();
  for (int i = 0; i < n; ++i) to[i] = static_cast<T>(scale[i] * r[i] / size);
  if (levels.empty()) solve_coarsest(correction.data());
  else cycle(0, correction.data());
  for (int i = 0; i < n; ++i) z[i] = scale[i] * size * correction[i];
}
// The correction for the residual of a level, with two steps of smoothing before and after that of the next one.
template <class T> void NodeSolver::Multigrid<T>::cycle(std::size_t l, T *correction) {
  auto &level = levels[l];
  const int n = level.rows;
  T *r = level.residual.own();
  // Brings the residual up to date with a change of the correction.
  const auto subtract = [&](int use) {
    level.change.exchange(use);
    subtract_product(level.matrix, level.change.data(use), r);
  };
  // Leaves the second change, use + 1, to be subtracted.
  const auto smooth = [&](int use) {
    T *first = level.change.own(use), *second = level.change.own(use + 1);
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
  std::fill(correction, correction + n, T(0));
  smooth(0);
  subtract(1);
  level.residual.exchange();
  if (l + 1 < levels.size()) {
    multiply(level.restriction, level.residual.data(), levels[l + 1].residual.own());
    cycle(l + 1, level.coarse.own());
  } else {
    if (bottom) multiply(level.restriction, level.residual.data(), right + right_begin);
    solve_coarsest(level.coarse.own());
  }
  level.coarse.exchange();
  T *change = level.change.own(2);
  multiply(level.prolongation, level.coarse.data(), change);
  for (int i = 0; i < n; ++i) correction[i] += change[i];
  subtract(2);
  smooth(3);
}
template <class T> void NodeSolver::Multigrid<T>::solve_coarsest(T *solution) {
  if (!bottom) return;
  bottom->barrier();
  multiply(inverse, right, solution);
}
} // namespace ps
