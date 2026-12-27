#pragma once
#include "types.hpp"
#include <atomic>
#include <memory>
#include <thread>
#if defined(__x86_64__)
#include <immintrin.h>
#endif

namespace ps {
// Lets MPI carry on with the messages that are under way: some move only while their sender is inside MPI. It has to
// look around for a message that nobody sends. MPICH would not for one in a communicator of this rank alone.
inline void carry_messages() {
  constexpr int unused_tag = 32767; // the highest tag that every MPI allows
  int found;
  MPI_Iprobe(MPI_ANY_SOURCE, unused_tag, MPI_COMM_WORLD, &found, MPI_STATUS_IGNORE);
}
// Until the counter, which another rank raises, has reached the value. That rank may be waiting for a message itself,
// and in the end for one from here, also of a library that shares MPI with us.
inline void await(const std::atomic<std::uint64_t> &counter, std::uint64_t value) {
  for (unsigned turns = 0; counter.load(std::memory_order_acquire) < value; ++turns)
    if (turns > 500) {
      std::this_thread::yield(); // more ranks than cores
      if (turns % 16 == 0) carry_messages();
    }
#if defined(__x86_64__)
    else if (turns > 20)
      _mm_pause();
#endif
}

// Ranks of one node that work on common arrays, without messages.
class NodeTeam {
  struct alignas(64) Line {
    std::atomic<std::uint64_t> count;
    std::array<double, 7> value;
  };
  MPI_Comm comm_ = MPI_COMM_NULL;
  int rank_ = 0, size_ = 1, group_; // group_: of ranks, whose sums one of them collects
  std::vector<MPI_Win> windows_;
  std::array<Line *, 2> members_{}, sums_{}; // by rank and by the first rank of a group; the sums alternate
  Line *released_ = nullptr;                 // by the first rank of a group
  std::uint64_t sum_ = 0;
  void *allocate_bytes(std::size_t bytes);
  void sum(double *values, int count);

public:
  explicit NodeTeam(MPI_Comm node, int group = 8); // collective, as is the end of its life
  ~NodeTeam();
  NodeTeam(const NodeTeam &) = delete;
  NodeTeam &operator=(const NodeTeam &) = delete;
  MPI_Comm comm() const { return comm_; }
  int rank() const { return rank_; }
  int size() const { return size_; }
  // An array for the whole team that starts a cache line. Collective. Its pages come to lie near the
  // rank that writes them first.
  template <class T> T *allocate(std::size_t count) { return static_cast<T *>(allocate_bytes(count * sizeof(T))); }
  // Sums over the team, with the same bits on every rank. No rank returns before all have come.
  template <std::size_t N> void sum(std::array<double, N> &values) {
    static_assert(N <= 7, "A sum has to fit in a cache line");
    sum(values.data(), static_cast<int>(N));
  }
  void barrier() { sum(nullptr, 0); }
};
// The team of all ranks of this node, in the order of the ranks of the communicator. Collective. If the environment
// has TALUS_RANKS_PER_NODE, groups of so many ranks count as nodes: a single one then tests the messages between nodes.
std::unique_ptr<NodeTeam> team_of_node(MPI_Comm comm);
// The ranks of a communicator by the nodes that they run on, which are numbered by their first ranks.
struct NodeMap {
  int node = 0;                        // of this rank
  std::vector<int> node_of, place_of;  // by rank; the place is the rank in the team of the node
  std::vector<std::vector<int>> ranks; // by node and place
  NodeMap(MPI_Comm comm, const NodeTeam &team);
};

// A vector that the ranks of a team have in parts, and entries of which they read from each other at some
// points of every iteration. The owner copies the entries for each reader into a block of its own, headed by
// a counter: the reader finds the signal and the entries together, and gets as few cache lines from another
// core as possible. Every point of the iteration has its own copy of the vector, because a rank that is late
// may still be reading. Before a copy is used again, a sum of the team has to come.
template <class T> class SharedVector {
  static constexpr int line = 64 / sizeof(T), head = sizeof(std::uint64_t) / sizeof(T);
  struct Block {
    int place;
    std::vector<int> entries; // of this rank's part
  };
  std::vector<Block> blocks_;  // for the readers
  std::vector<int> sources_;   // the places of the blocks that this rank reads
  std::vector<T *> copies_;
  std::vector<std::uint64_t> count_; // of the uses of each copy
  int begin_ = 0;
  std::atomic<std::uint64_t> &counter(int copy, int place) const {
    return *reinterpret_cast<std::atomic<std::uint64_t> *>(copies_[copy] + place);
  }

public:
  SharedVector() = default;
  // first: the first entry of every rank, and the end. columns: the entries that this rank reads, in any
  // order and number; they become the places of these entries in data(). Collective.
  SharedVector(NodeTeam &team, const std::vector<int> &first, std::vector<int> &columns, int copies);
  T *own(int copy = 0) { return copies_[copy] + begin_; } // this rank's part, with room for a multiple of 16
  const T *data(int copy = 0) const { return copies_[copy]; }
  // Hand out the entries of this rank's part, and wait for those of the others.
  void exchange(int copy = 0) {
    const auto count = ++count_[copy];
    T *all = copies_[copy];
    const T *part = all + begin_;
    for (const auto &block : blocks_) {
      T *to = all + block.place + head;
      for (int entry : block.entries) *to++ = part[entry];
      counter(copy, block.place).store(count, std::memory_order_release);
    }
    for (int place : sources_) await(counter(copy, place), count);
  }
};
} // namespace ps
