#include "talus/row_exchange.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <new>
#include <numeric>
#include <tuple>

namespace ps {
namespace {
enum { shares_tag = 3, solution_tag = 4, rows_tag = 5 };
constexpr std::size_t line = 64;
// What a rank has for a row. Without a row, it is there to let the other rank wait for this one.
struct Entry {
  int place, at; // in the box of this rank
  int number, rare;
};
int part_with(const std::vector<int> &first, int number) {
  return static_cast<int>(std::upper_bound(first.begin(), first.end(), number) - first.begin()) - 1;
}
} // namespace

RowExchange::RowExchange(MPI_Comm comm, PetscInt rows, const std::vector<PetscInt> &solved, int heading)
    : comm_(comm), heading_(heading), team_(team_of_node(comm)), map_(std::make_unique<NodeMap>(comm, *team_)) {
  number_rows(rows, solved);
}
RowExchange::RowExchange(MPI_Comm comm, PetscInt rows)
    : comm_(comm), heading_(0), team_(team_of_node(comm)), map_(std::make_unique<NodeMap>(comm, *team_)) {
  std::vector<PetscInt> solved;
  if (map_->node == 0) {
    const std::int64_t me = team_->rank(), members = team_->size();
    solved.resize(rows * (me + 1) / members - rows * me / members);
    std::iota(solved.begin(), solved.end(), static_cast<PetscInt>(rows * me / members));
  }
  number_rows(rows, solved);
}
void RowExchange::number_rows(PetscInt rows, const std::vector<PetscInt> &solved) {
  solves_ = mpi_count(solved.size());
  own_sums_.resize(solves_);
  int size;
  MPI_Comm_size(comm_, &size);
  std::vector<int> count(size);
  MPI_Allgather(&solves_, 1, MPI_INT, count.data(), 1, MPI_INT, comm_);
  home_ = map_->node_of[std::find_if(count.begin(), count.end() - 1, [](int n) { return n > 0; }) - count.begin()];
  part_.push_back(0);
  for (int rank : map_->ranks[home_]) part_.push_back(part_.back() + count[rank]);
  require(rows > 0 && part_.back() == rows, "The ranks that solve for the rows have to share a node");
  number_ = team_->allocate<int>(rows);
  solution_ = team_->allocate<double>(rows);
  if (map_->node == home_)
    for (int i = 0; i < solves_; ++i) {
      const int number = part_[team_->rank()] + i;
      number_[solved[i]] = number;
      solution_[number] = 0;
    }
  team_->barrier();
  // One rank of each node gets the numbers.
  MPI_Comm between;
  MPI_Comm_split(comm_, team_->rank() == 0 ? 0 : MPI_UNDEFINED, map_->node, &between);
  if (between != MPI_COMM_NULL) {
    MPI_Bcast(number_, mpi_count(rows), MPI_INT, home_, between);
    MPI_Comm_free(&between);
  }
  team_->barrier();
}
// Where the slices of the ranks of this node begin, and the end.
std::vector<int> RowExchange::divide(const std::vector<int> &numbers) const {
  if (map_->node == home_) return part_;
  // So that each has about as many entries, counted in groups of rows.
  const int members = team_->size();
  const std::int64_t rows = part_.back(), groups = std::min<std::int64_t>(rows, 64 * members);
  std::vector<int> count(groups + 1);
  for (int number : numbers) ++count[number * groups / rows + 1];
  MPI_Allreduce(MPI_IN_PLACE, count.data(), mpi_count(count.size()), MPI_INT, MPI_SUM, team_->comm());
  std::partial_sum(count.begin(), count.end(), count.begin());
  std::vector<int> first{0};
  for (int place = 1; place < members; ++place) {
    const auto before = static_cast<int>(std::int64_t(count.back()) * place / members);
    const std::int64_t group = std::lower_bound(count.begin(), count.end(), before) - count.begin();
    first.push_back(static_cast<int>((group * rows + groups - 1) / groups));
  }
  first.push_back(part_.back());
  return first;
}
void RowExchange::connect(const std::vector<PetscInt> &rows, int often) {
  const int me = team_->rank(), members = team_->size(), count = mpi_count(rows.size());
  const bool home = map_->node == home_;
  std::vector<int> numbers;
  for (const auto row : rows) numbers.push_back(number_[row]);
  const auto first = divide(numbers);
  // The rank that a rank without rows gets the heading from.
  const int any = home ? part_with(first, 0) : 0;

  slices_.clear();
  std::vector<std::vector<Entry>> own(members);
  std::vector<std::tuple<int, bool, int, int>> sorted; // slice, rare, number, place in the list
  for (int i = 0; i < count; ++i) sorted.emplace_back(part_with(first, numbers[i]), i >= often, numbers[i], i);
  std::sort(sorted.begin(), sorted.end());
  places_.clear();
  numbers_.clear();
  for (const auto &[slice, rare, number, place] : sorted) {
    const int at = mpi_count(places_.size());
    if (slices_.empty() || slices_.back().place != slice) slices_.push_back({slice, at, 0, 0, at});
    slices_.back().often += !rare;
    ++slices_.back().count;
    own[slice].push_back({me, at, number, rare});
    places_.push_back(place);
    numbers_.push_back(number);
  }
  if (rows.empty()) {
    slices_.push_back({any, 0, 0, 0, 0});
    own[any].push_back({me, 0, -1, 0});
  }
  // Pieces of consecutive entries, as they arrive from the ranks of this node, and their rows here.
  const auto sort_in = [](const std::vector<Entry> &all, std::vector<Piece> &pieces, std::vector<int> &here, auto &&row) {
    pieces.clear();
    here.clear();
    for (const auto &e : all) {
      const bool next = !pieces.empty() && pieces.back().place == e.place && e.number >= 0 &&
                        pieces.back().first + pieces.back().count == e.at;
      if (!next) pieces.push_back({e.place, e.at, 0, 0, mpi_count(here.size())});
      if (e.number < 0) continue;
      ++pieces.back().count;
      pieces.back().often += !e.rare;
      here.push_back(row(e.number));
    }
  };
  const auto shares = exchange_records(std::move(own), team_->comm());
  slice_.clear();
  if (home) {
    sums_.resize(solves_);
    sort_in(shares, givers_, entries_, [&](int number) { return number - first[me]; });
  } else {
    for (const auto &e : shares)
      if (e.number >= 0) slice_.push_back(e.number);
    std::sort(slice_.begin(), slice_.end());
    slice_.erase(std::unique(slice_.begin(), slice_.end()), slice_.end());
    sums_.resize(slice_.size());
    sort_in(shares, givers_, entries_, [&](int number) {
      return static_cast<int>(std::lower_bound(slice_.begin(), slice_.end(), number) - slice_.begin());
    });
  }

  // The ranks of the other nodes tell which rows are in their messages. The first one of each node has a message in
  // any case, with the heading.
  const auto &solvers = map_->ranks[home_];
  letters_.clear();
  letter_numbers_.clear();
  letter_solvers_.clear();
  partner_ = -1;
  if (home) {
    std::vector<std::vector<Entry>> passed(members);
    for (int node = 0; node < static_cast<int>(map_->ranks.size()); ++node)
      for (std::size_t place = me; node != home_ && place < map_->ranks[node].size(); place += members) {
        const int rank = map_->ranks[node][place], begin = mpi_count(letter_numbers_.size());
        MPI_Status status;
        int length;
        MPI_Probe(rank, rows_tag, comm_, &status);
        MPI_Get_count(&status, MPI_INT, &length);
        letter_numbers_.resize(begin + length);
        MPI_Recv(letter_numbers_.data() + begin, length, MPI_INT, rank, rows_tag, comm_, MPI_STATUS_IGNORE);
        if (length > 0 || place == 0) letters_.push_back({rank, begin, length, 0});
        if (length == 0 && place == 0) passed[any].push_back({me, 0, -1, 0});
        for (int i = begin; i < begin + length; ++i)
          passed[part_with(part_, letter_numbers_[i])].push_back({me, i, letter_numbers_[i], 0});
      }
    for (int place = 0; place < members; ++place)
      if (!passed[place].empty()) letter_solvers_.push_back(place);
    sort_in(exchange_records(std::move(passed), team_->comm()), arrivals_, arrival_rows_,
            [&](int number) { return number - part_[me]; });
  } else {
    const int partner = solvers[me % solvers.size()];
    MPI_Send(slice_.data(), mpi_count(slice_.size()), MPI_INT, partner, rows_tag, comm_);
    if (!slice_.empty() || me == 0) partner_ = partner;
  }
  std::size_t end = 0;
  for (auto &l : letters_) { // each begins a page
    constexpr std::size_t page = page_size / sizeof(double);
    l.out = end;
    end += (heading_ + l.count + page - 1) / page * page;
  }
  out_.resize(end);
  in_.resize(heading_ + slice_.size());
  provide_boxes(count, mpi_count(letter_numbers_.size()));
}
// Boxes that are large enough for all ranks of the node.
void RowExchange::provide_boxes(int shares, int letters) {
  std::array<int, 2> wanted{shares, letters};
  MPI_Allreduce(MPI_IN_PLACE, wanted.data(), 2, MPI_INT, MPI_MAX, team_->comm());
  if (boxes_team_ && wanted[0] <= capacity_[0] && wanted[1] <= capacity_[1]) return;
  for (int i = 0; i < 2; ++i) capacity_[i] = std::max(capacity_[i], wanted[i] + wanted[i] / 2);
  boxes_team_.reset(); // gives back its memory before the next one takes some
  boxes_team_ = std::make_unique<NodeTeam>(team_->comm());
  const auto lines = [](std::size_t count) { return (count * sizeof(double) + line - 1) / line * line; };
  const std::size_t to_shares = 3 * line + lines(heading_), to_letters = to_shares + lines(capacity_[0]);
  // Each box begins a page, which comes to lie near the rank that writes it.
  const std::size_t stride = (to_letters + lines(capacity_[1]) + page_size - 1) / page_size * page_size;
  std::size_t space = stride * team_->size() + page_size;
  void *memory = boxes_team_->allocate<char>(space);
  char *box = static_cast<char *>(std::align(page_size, stride * team_->size(), memory, space));
  boxes_.clear();
  for (int place = 0; place < team_->size(); ++place, box += stride) {
    const auto counter = [&](int i) { return reinterpret_cast<std::atomic<std::uint64_t> *>(box + i * line); };
    const auto numbers = [&](std::size_t at) { return reinterpret_cast<double *>(box + at); };
    boxes_.push_back({counter(0), counter(1), counter(2), numbers(3 * line), numbers(to_shares), numbers(to_letters)});
  }
  const auto &mine = boxes_[team_->rank()];
  for (auto *counter : {mine.given, mine.arrived, mine.solved}) new (counter) std::atomic<std::uint64_t>(round_);
  std::fill(mine.heading, mine.letters + capacity_[1], 0.);
  boxes_team_->barrier();
}
void RowExchange::finish_sends() {
  MPI_Waitall(mpi_count(sends_.size()), sends_.data(), MPI_STATUSES_IGNORE);
  sends_.clear();
}
void RowExchange::give(const double *shares, bool all) {
  ++round_;
  const auto &box = boxes_[team_->rank()];
  receives_.clear();
  for (const auto &l : letters_)
    MPI_Irecv(box.letters + l.first, l.count, MPI_DOUBLE, l.rank, shares_tag, comm_, &receives_.emplace_back());
  for (const auto &s : slices_)
    for (int i = s.first; i < s.first + (all ? s.count : s.often); ++i) box.shares[i] = shares[places_[i]];
  box.given->store(round_, std::memory_order_release);
  std::fill(sums_.begin(), sums_.end(), 0.);
  for (const auto &g : givers_) {
    await(*boxes_[g.place].given, round_);
    const double *from = boxes_[g.place].shares + g.first;
    const int *entry = entries_.data() + g.begin;
    for (int i = 0; i < (all ? g.count : g.often); ++i) sums_[entry[i]] += from[i];
  }
  if (partner_ >= 0)
    MPI_Isend(sums_.data(), mpi_count(sums_.size()), MPI_DOUBLE, partner_, shares_tag, comm_, &sends_.emplace_back());
  MPI_Waitall(mpi_count(receives_.size()), receives_.data(), MPI_STATUSES_IGNORE);
  box.arrived->store(round_, std::memory_order_release);
}
void RowExchange::add(double *sums) {
  std::copy(sums_.begin(), sums_.end(), sums);
  for (const auto &a : arrivals_) {
    await(*boxes_[a.place].arrived, round_);
    const double *from = boxes_[a.place].letters + a.first;
    const int *row = arrival_rows_.data() + a.begin;
    for (int i = 0; i < a.count; ++i) sums[row[i]] += from[i];
  }
}
void RowExchange::hand_out(const double *solution, const double *heading) {
  const auto &box = boxes_[team_->rank()];
  std::copy_n(solution, solves_, solution_ + part_[team_->rank()]);
  std::copy_n(heading, heading_, box.heading);
  box.solved->store(round_, std::memory_order_release);
}
void RowExchange::take(double *values, double *heading) {
  for (int place : letter_solvers_) await(*boxes_[place].solved, round_);
  for (const auto &l : letters_) {
    double *letter = out_.data() + l.out;
    double *next = std::copy_n(boxes_[letter_solvers_.front()].heading, heading_, letter);
    for (int i = l.first; i < l.first + l.count; ++i) *next++ = solution_[letter_numbers_[i]];
    MPI_Isend(letter, heading_ + l.count, MPI_DOUBLE, l.rank, solution_tag, comm_, &sends_.emplace_back());
  }
  if (partner_ >= 0) {
    MPI_Recv(in_.data(), mpi_count(in_.size()), MPI_DOUBLE, partner_, solution_tag, comm_, MPI_STATUS_IGNORE);
    for (std::size_t i = 0; i < slice_.size(); ++i) solution_[slice_[i]] = in_[heading_ + i];
    const auto &box = boxes_[team_->rank()];
    std::copy_n(in_.data(), heading_, box.heading);
    box.solved->store(round_, std::memory_order_release);
  }
  for (const auto &s : slices_) {
    await(*boxes_[s.place].solved, round_);
    for (int i = s.first; i < s.first + s.count; ++i) values[places_[i]] = solution_[numbers_[i]];
  }
  std::copy_n(boxes_[slices_.front().place].heading, heading_, heading);
  finish_sends();
}
void RowExchange::sum(double *values) {
  give(values, true);
  if (map_->node == home_) {
    add(own_sums_.data());
    hand_out(own_sums_.data(), nullptr);
  }
  take(values, nullptr);
}
void RowExchange::pass() {
  team_->barrier(); // others may still be reading what this rank gave
  finish_sends();
}
} // namespace ps
