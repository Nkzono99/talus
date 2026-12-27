#include "talus/node_team.hpp"
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <memory>
#include <new>
#include <numeric>

namespace ps {
NodeTeam::NodeTeam(MPI_Comm node, int group) : group_(group) {
  MPI_Comm_dup(node, &comm_);
  MPI_Comm_rank(comm_, &rank_);
  MPI_Comm_size(comm_, &size_);
  auto *lines = allocate<Line>(5 * size_);
  if (rank_ == 0)
    for (int i = 0; i < 5 * size_; ++i) new (lines + i) Line{};
  MPI_Barrier(comm_);
  for (int i = 0; i < 2; ++i) {
    members_[i] = lines + i * size_;
    sums_[i] = lines + (2 + i) * size_;
  }
  released_ = lines + 4 * size_;
}
NodeTeam::~NodeTeam() {
  // To give the memory back is collective. After a failure of this rank alone the others
  // would never come, and the run has to reach its MPI_Abort.
  if (std::uncaught_exceptions() > 0) return;
  for (auto &window : windows_) MPI_Win_free(&window);
  MPI_Comm_free(&comm_);
}
void *NodeTeam::allocate_bytes(std::size_t bytes) {
  constexpr std::size_t line = 64;
  MPI_Win window;
  void *memory = nullptr;
  MPI_Win_allocate_shared(rank_ == 0 ? static_cast<MPI_Aint>(bytes + line) : 0, 1, MPI_INFO_NULL, comm_, &memory,
                          &window);
  windows_.push_back(window);
  MPI_Aint size;
  int unit;
  MPI_Win_shared_query(window, 0, &size, &unit, &memory);
  // Every rank maps the pages to addresses of its own, but with the same offset in the page.
  std::size_t space = bytes + line;
  return std::align(line, bytes, memory, space);
}
void NodeTeam::sum(double *values, int count) {
  ++sum_;
  auto *members = members_[sum_ % 2], *sums = sums_[sum_ % 2];
  const int first = rank_ - rank_ % group_, end = std::min(size_, first + group_);
  auto &released = released_[first];
  const auto put = [&](Line &line) {
    std::copy(values, values + count, line.value.begin());
    line.count.store(sum_, std::memory_order_release);
  };
  if (rank_ != first) {
    put(members[rank_]);
    await(released.count, sum_);
    std::copy(released.value.begin(), released.value.begin() + count, values);
    return;
  }
  for (int other = first + 1; other < end; ++other) {
    await(members[other].count, sum_);
    for (int i = 0; i < count; ++i) values[i] += members[other].value[i];
  }
  if (size_ > group_) {
    // Two sets of lines: a rank that is already in the next sum leaves the values of this one alone.
    put(sums[first]);
    std::fill(values, values + count, 0.);
    for (int group = 0; group < size_; group += group_) {
      await(sums[group].count, sum_);
      for (int i = 0; i < count; ++i) values[i] += sums[group].value[i];
    }
  }
  put(released);
}

std::unique_ptr<NodeTeam> team_of_node(MPI_Comm comm) {
  const char *limit = std::getenv("TALUS_RANKS_PER_NODE");
  const int most = limit ? std::atoi(limit) : 0;
  int rank, place;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm node, group;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
  MPI_Comm_rank(node, &place);
  MPI_Comm_split(node, most > 0 ? place / most : 0, place, &group);
  auto team = std::make_unique<NodeTeam>(group);
  MPI_Comm_free(&group);
  MPI_Comm_free(&node);
  return team;
}
NodeMap::NodeMap(MPI_Comm comm, const NodeTeam &team) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  int leader = rank;
  MPI_Bcast(&leader, 1, MPI_INT, 0, team.comm());
  std::vector<int> leaders(size), number(size, -1);
  MPI_Allgather(&leader, 1, MPI_INT, leaders.data(), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) {
    int &its = number[leaders[r]];
    if (its < 0) {
      its = static_cast<int>(ranks.size());
      ranks.emplace_back();
    }
    node_of.push_back(its);
    place_of.push_back(static_cast<int>(ranks[its].size()));
    ranks[its].push_back(r);
  }
  node = node_of[rank];
  require(place_of[rank] == team.rank(), "The places of a team have to follow the ranks");
}

template <class T>
SharedVector<T>::SharedVector(NodeTeam &team, const std::vector<int> &first, std::vector<int> &columns, int copies)
    : count_(copies) {
  static_assert(std::atomic<std::uint64_t>::is_always_lock_free, "The counters are shared between processes");
  const int me = team.rank(), size = team.size();
  const auto owner = [&](int entry) {
    return static_cast<int>(std::upper_bound(first.begin(), first.end(), entry) - first.begin()) - 1;
  };
  // The entries to read, by owner because the parts follow each other, and the requests of the others.
  std::vector<int> wanted;
  for (int entry : columns)
    if (entry < first[me] || entry >= first[me + 1]) wanted.push_back(entry);
  std::sort(wanted.begin(), wanted.end());
  wanted.erase(std::unique(wanted.begin(), wanted.end()), wanted.end());
  std::vector<int> reads(size), asked(size), reads_at(size + 1), asked_at(size + 1);
  for (int entry : wanted) ++reads[owner(entry)];
  MPI_Alltoall(reads.data(), 1, MPI_INT, asked.data(), 1, MPI_INT, team.comm());
  std::partial_sum(reads.begin(), reads.end(), reads_at.begin() + 1);
  std::partial_sum(asked.begin(), asked.end(), asked_at.begin() + 1);
  std::vector<int> requests(asked_at.back());
  MPI_Alltoallv(wanted.data(), reads.data(), reads_at.data(), MPI_INT, requests.data(), asked.data(), asked_at.data(),
                MPI_INT, team.comm());
  int length = (first[me + 1] - first[me] + 15) / 16 * 16;
  std::vector<int> place(size), source(size);
  for (int rank = 0; rank < size; ++rank)
    if (asked[rank] > 0) {
      place[rank] = length;
      length += (head + asked[rank] + line - 1) / line * line;
    }
  int end = 0;
  MPI_Scan(&length, &end, 1, MPI_INT, MPI_SUM, team.comm());
  begin_ = end - length;
  for (int rank = 0; rank < size; ++rank)
    if (asked[rank] > 0) {
      Block block{place[rank] += begin_, {}};
      for (int i = asked_at[rank]; i < asked_at[rank + 1]; ++i) block.entries.push_back(requests[i] - first[me]);
      blocks_.push_back(std::move(block));
    }
  MPI_Alltoall(place.data(), 1, MPI_INT, source.data(), 1, MPI_INT, team.comm());
  for (int rank = 0; rank < size; ++rank)
    if (reads[rank] > 0) sources_.push_back(source[rank]);
  for (int &entry : columns)
    if (entry >= first[me] && entry < first[me + 1]) entry += begin_ - first[me];
    else {
      const int rank = owner(entry);
      const auto at = std::lower_bound(wanted.begin() + reads_at[rank], wanted.begin() + reads_at[rank + 1], entry);
      entry = source[rank] + head + static_cast<int>(at - wanted.begin()) - reads_at[rank];
    }
  MPI_Bcast(&end, 1, MPI_INT, size - 1, team.comm()); // the length of the whole array
  for (int copy = 0; copy < copies; ++copy) {
    copies_.push_back(team.allocate<T>(end));
    std::fill(own(copy), own(copy) + length, T(0));
    for (const auto &block : blocks_) new (copies_[copy] + block.place) std::atomic<std::uint64_t>(0);
  }
  team.barrier();
}
template class SharedVector<float>;
template class SharedVector<double>;
} // namespace ps
