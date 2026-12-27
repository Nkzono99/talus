#pragma once
#include "mesh.hpp"
#include "node_team.hpp"
#include "particle_store.hpp"
#include "phases.hpp"
#include <memory>

namespace ps {
// What travels of a particle. One that is at rest in a cell of another rank takes a single record, with all that
// the store of that rank needs. One that is still under way has more records behind this one.
struct alignas(32) Parcel : ParticleStore::Row {
  // The tag has the cell, at its new rank, and the species as in the store, and above them:
  static constexpr int crossings_at = ParticleStore::cell_bits + ParticleStore::species_bits, more_at = 62;
  static std::uint64_t make_tag(int cell, int species, int crossings, int more) {
    return static_cast<std::uint64_t>(more) << more_at | static_cast<std::uint64_t>(crossings) << crossings_at |
           static_cast<std::uint64_t>(species) << ParticleStore::cell_bits | static_cast<std::uint64_t>(cell);
  }
  int crossings() const { return static_cast<int>(tag >> crossings_at & ((1u << (more_at - crossings_at)) - 1)); }
  int more() const { return static_cast<int>(tag >> more_at); } // further records of this particle
};

// The ranks of a communicator by the nodes that they run on, which are numbered by their first ranks.
struct NodeMap {
  int node = 0;                        // of this rank
  std::vector<int> node_of, place_of;  // by rank; the place is the rank in the team of the node
  std::vector<std::vector<int>> ranks; // by node and place
  NodeMap(MPI_Comm comm, const NodeTeam &team);
};
// The team of the ranks on this node. With most > 0, groups of so many ranks count as nodes. Collective.
std::unique_ptr<NodeTeam> team_of_node(MPI_Comm comm, int most = 0);

// Particles for other ranks. In every step there is a first exchange, by start, receive and complete, and then
// pass_on until nothing is left anywhere.
//
// Ranks of one node read the records where the sender has put them, in common memory. In the first exchange a near
// rank on another node gets a message, empty or not. All the rest is little: what goes to the other ranks there,
// and everything after the first exchange. It takes a single message from each node to each other one, which also
// says what is left on that node. No other global step is needed to find the end.
//
// The records arrive in an order that depends only on the pushes and on which ranks share a node.
class FlightExchange {
public:
  struct Left {
    std::uint64_t flights = 0; // that this exchange has carried between any ranks
    bool waiting = false;      // some rank has called with waiting
  };
  // At most so many ranks share memory, in nodes that connect from now on; 0: all of a node.
  static void share_among(int ranks) { most_ = ranks; }

  // To be called before the first push of a step. Collective the first time and for a new communicator. A target of
  // a rank has this rank among its sources, and the same holds for the near ones.
  void connect(const FlightNeighbors &, MPI_Comm);
  // Queues a particle: its record and more() further ones.
  void push(const Parcel *records, int destination);
  bool empty() const;
  // Hands over what is queued.
  void start();
  // Calls take(const Parcel *records) for each particle that arrives.
  template <class Take> void receive(Take take);
  // Returns when this rank's messages have arrived.
  void complete();
  // One more exchange, for all ranks together.
  template <class Take> Left pass_on(bool waiting, Take take) {
    const auto left = gather_rest(waiting);
    if (left.flights > 0) {
      const PhaseScope scope(Phase::route);
      for (int place = 0; place < team_->size(); ++place) read(late(), place, take);
      for (int place : relays_) read(boxes_[relay], place, take);
    }
    ++turn_; // others may still be reading
    return left;
  }

private:
  // Records of one rank for several readers, in the memory of the team. The readers are the ranks of the node, by
  // place, and the other nodes.
  struct Slip {
    std::atomic<std::uint64_t> round; // of the first exchanges
    std::uint32_t first, count;       // of the entries for this reader
  };
  struct Entry {
    std::uint32_t at; // of the first record of a particle
    int destination;
  };
  struct Box {
    std::size_t slips = 0, entries = 0, records = 0; // bytes from the start of a rank's memory
    std::size_t capacity = 0;                        // records
    std::size_t used = 0, wanted = 0;                // by this rank
    std::vector<std::pair<int, Entry>> letters; // of this rank, with their readers
  };
  enum { first, turns, relay = turns + 2, box_count }; // two boxes take turns after the first exchange
  // A particle without a place in a box.
  struct Spilled {
    int box, destination;
    std::vector<Parcel> records;
  };
  static inline int most_ = 0;

  MPI_Comm comm_ = MPI_COMM_NULL;
  FlightNeighbors neighbors_;
  std::unique_ptr<NodeTeam> team_;
  std::unique_ptr<NodeMap> map_;
  char *memory_ = nullptr; // of the ranks of the team, stride_ bytes for each
  std::size_t stride_ = 0;
  std::array<Box, box_count> boxes_;
  std::vector<Spilled> spilled_;
  std::vector<int> relays_;                    // places of the ranks with partners
  std::vector<std::pair<int, int>> partners_;  // node and rank: what this rank exchanges for its node
  std::vector<int> way_;                       // by rank, in the first exchange: a queue, or one of these
  static constexpr int beside = -1, afterwards = -2;
  std::vector<int> beside_sources_;            // places
  std::vector<int> message_targets_, message_sources_;
  std::vector<std::vector<Parcel>> queues_;    // by message target
  std::vector<MPI_Request> sends_;
  std::vector<Parcel> received_;
  std::vector<std::uint32_t> next_;            // of post
  std::uint64_t round_ = 0, turn_ = 0;
  bool started_ = false;

  Box &late() { return boxes_[turns + turn_ % 2]; }
  int readers() const { return team_->size() + static_cast<int>(map_->ranks.size()); }
  Slip *slips(const Box &box, int place) const { return at<Slip>(place, box.slips); }
  Entry *entries(const Box &box, int place) const { return at<Entry>(place, box.entries); }
  Parcel *parcels(const Box &box, int place) const { return at<Parcel>(place, box.records); }
  template <class T> T *at(int place, std::size_t bytes) const {
    return reinterpret_cast<T *>(memory_ + stride_ * place + bytes);
  }
  void allocate(std::size_t for_first, std::size_t for_others);
  void grow();
  bool put(Box &, const Parcel *, int destination);
  void post(Box &, std::uint64_t round);
  void progress();
  std::size_t receive_messages();
  Left gather_rest(bool waiting);
  void exchange_between_nodes(std::array<double, 3> &sums);
  template <class Take> void read(const Box &box, int place, Take &take) const {
    const auto &slip = slips(box, place)[team_->rank()];
    const auto *entry = entries(box, place) + slip.first;
    const auto *records = parcels(box, place);
    constexpr std::uint32_t ahead = 8;
    for (std::uint32_t i = 0; i < slip.count; ++i) {
      if (i + ahead < slip.count) {
        const char *next = reinterpret_cast<const char *>(records + entry[i + ahead].at);
        __builtin_prefetch(next);
        __builtin_prefetch(next + sizeof(Parcel) - 1);
      }
      take(records + entry[i].at);
    }
  }
};
template <class Take> void FlightExchange::receive(Take take) {
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::exchange);
  for (int place : beside_sources_) {
    const auto &round = slips(boxes_[first], place)[team_->rank()].round;
    if (round.load(std::memory_order_acquire) < round_) {
      clock.enter(Phase::exchange);
      await(round, round_, [this] { progress(); });
    }
    clock.enter(Phase::route);
    read(boxes_[first], place, take);
  }
  clock.enter(Phase::exchange);
  const auto count = receive_messages();
  clock.enter(Phase::route);
  for (std::size_t i = 0; i < count; i += 1 + received_[i].more()) take(&received_[i]);
  clock.enter(caller);
}
} // namespace ps
