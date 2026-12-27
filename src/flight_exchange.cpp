#include "talus/flight_exchange.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <cstring>
#include <numeric>

namespace ps {
namespace {
enum { first_tag = 1, late_tag = 2 };
// Begins a message from one node to another one. The records of the particles follow, and then their destinations.
struct Head {
  double flights, waiting; // on the whole node, in one of its messages
  std::int64_t particles, records;
};
static_assert(sizeof(Head) % alignof(Parcel) == 0);
constexpr int most_lanes = 8; // between two nodes
} // namespace

void FlightExchange::connect(const FlightNeighbors &neighbors, MPI_Comm comm) {
  started_ = false;
  if (comm == comm_ && neighbors == neighbors_) return;
  require(empty() && sends_.empty(), "Neighbors changed during an exchange");
  if (comm != comm_) {
    comm_ = comm;
    memory_ = nullptr;
    team_ = team_of_node(comm);
    map_ = std::make_unique<NodeMap>(comm, *team_);
    round_ = turn_ = 0;
    allocate(1024, 256);
    // Every two nodes have a few lanes between them, and the ranks of a node have about as many lanes each.
    const auto members = [&](int node) { return static_cast<int>(map_->ranks[node].size()); };
    const int others = static_cast<int>(map_->ranks.size()) - 1;
    const auto place = [&](int node, int other, int lane, int count) {
      const int k = (other - (other > node)) * count + lane, all = others * count;
      return all <= members(node) ? k * members(node) / all : k % members(node);
    };
    relays_.clear();
    lanes_.clear();
    for (int other = 0; other <= others; ++other) {
      if (other == map_->node) continue;
      const int here = team_->size(), count = std::clamp(std::min(here, members(other)) / others, 1, most_lanes);
      for (int lane = 0; lane < count; ++lane) {
        const int mine = place(map_->node, other, lane, count);
        if (std::find(relays_.begin(), relays_.end(), mine) == relays_.end()) relays_.push_back(mine);
        if (mine == team_->rank())
          lanes_.push_back({other, map_->ranks[other][place(other, map_->node, lane, count)], lane * here / count,
                            (lane + 1) * here / count, {}, {}});
      }
    }
    std::sort(relays_.begin(), relays_.end());
  }
  neighbors_ = neighbors;
  way_.assign(map_->node_of.size(), nowhere);
  beside_sources_.clear();
  message_targets_.clear();
  message_sources_.clear();
  for (int rank : neighbors.targets) way_[rank] = map_->node_of.at(rank) == map_->node ? beside : afterwards;
  for (int rank : neighbors.near_targets)
    if (map_->node_of.at(rank) != map_->node) {
      way_[rank] = static_cast<int>(message_targets_.size());
      message_targets_.push_back(rank);
    }
  for (int rank : neighbors.sources)
    if (map_->node_of.at(rank) == map_->node) beside_sources_.push_back(map_->place_of[rank]);
  for (int rank : neighbors.near_sources)
    if (map_->node_of.at(rank) != map_->node) message_sources_.push_back(rank);
  queues_.assign(message_targets_.size(), {});
}
bool FlightExchange::empty() const {
  return spilled_.empty() &&
         std::all_of(boxes_.begin(), boxes_.end(), [](const Box &box) { return box.letters.empty(); }) &&
         std::all_of(queues_.begin(), queues_.end(), [](const auto &records) { return records.empty(); });
}
// Collective for the team. The memory is new, and the boxes are empty.
void FlightExchange::allocate(std::size_t for_first, std::size_t for_others) {
  if (memory_) team_ = std::make_unique<NodeTeam>(team_->comm()); // the old one gives back its memory
  stride_ = 0;
  const auto part = [&](std::size_t bytes) {
    const auto begin = stride_;
    stride_ += (bytes + 63) / 64 * 64;
    return begin;
  };
  for (auto &box : boxes_) {
    box = {};
    box.capacity = &box == &boxes_[first] ? for_first : for_others;
    box.slips = part(readers() * sizeof(Slip));
    box.entries = part(box.capacity * sizeof(Entry));
    box.records = part(box.capacity * sizeof(Parcel));
  }
  stride_ = (stride_ + page_size - 1) / page_size * page_size;
  // Each rank's part begins a page, which comes to lie near this rank with its first use.
  std::size_t space = stride_ * team_->size() + page_size;
  void *memory = team_->allocate<char>(space);
  memory_ = static_cast<char *>(std::align(page_size, stride_ * team_->size(), memory, space));
  for (const auto &box : boxes_)
    for (int reader = 0; reader < readers(); ++reader) new (slips(box, team_->rank()) + reader) Slip{{0}, 0, 0};
  team_->barrier();
}
// Collective for the team, while nobody reads: makes the boxes so large that all particles find a place.
void FlightExchange::grow() {
  auto kept = std::move(spilled_);
  spilled_.clear();
  std::array<std::uint64_t, 2> wanted{boxes_[first].wanted, 0};
  for (int number = turns; number < box_count; ++number) {
    const auto &box = boxes_[number];
    wanted[1] = std::max<std::uint64_t>(wanted[1], box.wanted);
    for (const auto &letter : box.letters) {
      const auto *records = parcels(box, team_->rank()) + letter.second.at;
      kept.push_back({number, letter.second.destination, {records, records + 1 + records->more()}});
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, wanted.data(), 2, MPI_UINT64_T, MPI_MAX, team_->comm());
  const auto enough = [](std::size_t capacity, std::uint64_t wanted) {
    return wanted > capacity ? wanted + wanted / 2 : capacity;
  };
  allocate(enough(boxes_[first].capacity, wanted[0]), enough(boxes_[turns].capacity, wanted[1]));
  for (const auto &letter : kept)
    require(put(boxes_[letter.box], letter.records.data(), letter.destination), "A box for flights is too small");
  for (int number = turns; number < box_count; ++number) post(boxes_[number], 0);
  team_->barrier();
}
bool FlightExchange::put(Box &box, const Parcel *records, int destination) {
  const std::size_t count = 1 + records->more();
  box.wanted += count;
  if (box.used + count > box.capacity) return false;
  const int node = map_->node_of[destination];
  const int reader = node == map_->node ? map_->place_of[destination] : team_->size() + node;
  std::copy_n(records, count, parcels(box, team_->rank()) + box.used);
  box.letters.push_back({reader, {static_cast<std::uint32_t>(box.used), destination}});
  box.used += count;
  return true;
}
// Lists the particles in the box by their readers.
void FlightExchange::post(Box &box, std::uint64_t round) {
  next_.assign(readers() + 1, 0);
  for (const auto &letter : box.letters) ++next_[letter.first + 1];
  std::partial_sum(next_.begin(), next_.end(), next_.begin());
  auto *slip = slips(box, team_->rank());
  for (int reader = 0; reader < readers(); ++reader) {
    slip[reader].first = next_[reader];
    slip[reader].count = next_[reader + 1] - next_[reader];
  }
  auto *entry = entries(box, team_->rank());
  for (const auto &letter : box.letters) entry[next_[letter.first]++] = letter.second;
  for (int reader = 0; reader < readers(); ++reader) slip[reader].round.store(round, std::memory_order_release);
}
void FlightExchange::push(const Parcel *records, int destination) {
  require(destination >= 0 && static_cast<std::size_t>(destination) < way_.size() && way_[destination] != nowhere,
          "A flight to a rank that is no neighbor");
  const int way = started_ ? afterwards : way_[destination];
  if (way >= 0) {
    queues_[way].insert(queues_[way].end(), records, records + 1 + records->more());
    return;
  }
  if (way == beside && put(boxes_[first], records, destination)) return;
  if (!put(late(), records, destination))
    spilled_.push_back({static_cast<int>(&late() - boxes_.data()), destination, {records, records + 1 + records->more()}});
}
void FlightExchange::start() {
  require(!started_ && sends_.empty(), "The previous exchange is not complete");
  started_ = true;
  sends_.resize(message_targets_.size());
  const MpiRecord<Parcel> type;
  for (std::size_t i = 0; i < message_targets_.size(); ++i)
    MPI_Isend(queues_[i].data(), mpi_count(queues_[i].size()), type, message_targets_[i], first_tag, comm_, &sends_[i]);
  post(boxes_[first], ++round_);
}
void FlightExchange::progress() {
  int done;
  if (!sends_.empty()) MPI_Testall(mpi_count(sends_.size()), sends_.data(), &done, MPI_STATUSES_IGNORE);
}
// All messages of the first exchange, in the order of their sources. Returns the number of records.
std::size_t FlightExchange::receive_messages() {
  const MpiRecord<Parcel> type;
  std::vector<MPI_Message> messages(message_sources_.size());
  std::vector<int> counts(message_sources_.size());
  std::size_t total = 0;
  for (std::size_t i = 0; i < messages.size(); ++i) {
    MPI_Status status;
    MPI_Mprobe(message_sources_[i], first_tag, comm_, &messages[i], &status);
    MPI_Get_count(&status, type, &counts[i]);
    total += counts[i];
  }
  if (received_.size() < total) received_.resize(total + total / 2);
  std::vector<MPI_Request> requests(messages.size());
  auto *next = received_.data();
  for (std::size_t i = 0; i < messages.size(); ++i) {
    MPI_Imrecv(next, counts[i], type, &messages[i], &requests[i]);
    next += counts[i];
  }
  MPI_Waitall(mpi_count(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  return total;
}
void FlightExchange::complete() {
  MPI_Waitall(mpi_count(sends_.size()), sends_.data(), MPI_STATUSES_IGNORE);
  sends_.clear();
  for (auto &queue : queues_) queue.clear();
}
FlightExchange::Left FlightExchange::gather_rest(bool waiting) {
  require(started_ && sends_.empty(), "The first exchange is not complete");
  const auto empty_box = [](Box &box) {
    box.letters.clear();
    box.used = box.wanted = 0;
  };
  empty_box(boxes_[relay]);
  post(late(), 0);
  const auto lacks = [&] {
    return !spilled_.empty() || std::any_of(boxes_.begin(), boxes_.end(), [](const Box &box) { return box.wanted > box.capacity; });
  };
  // No rank gets past the sum before all have read what was here before.
  std::array<double, 3> sums{double(late().letters.size() + spilled_.size()), double(waiting), double(lacks())};
  team_->sum(sums);
  empty_box(boxes_[turns + (turn_ + 1) % 2]);
  if (sums[2] > 0) grow();
  empty_box(boxes_[first]);
  if (map_->ranks.size() > 1) {
    exchange_between_nodes(sums);
    if (sums[2] > 0) grow();
  }
  return {static_cast<std::uint64_t>(sums[0]), sums[1] > 0};
}
// Takes the sums over the team, returns those over all ranks and whether the team needs larger boxes.
void FlightExchange::exchange_between_nodes(std::array<double, 3> &sums) {
  std::vector<MPI_Request> sends(lanes_.size());
  for (std::size_t i = 0; i < lanes_.size(); ++i) {
    auto &lane = lanes_[i];
    const bool tells = lane.first == 0;
    Head head{tells ? sums[0] : 0, tells ? sums[1] : 0, 0, 0};
    const auto each = [&](auto &&use) {
      for (int place = lane.first; sums[0] > 0 && place < lane.end; ++place) {
        const auto &slip = slips(late(), place)[team_->size() + lane.node];
        const auto *entry = entries(late(), place) + slip.first;
        for (std::uint32_t j = 0; j < slip.count; ++j) use(parcels(late(), place) + entry[j].at, entry[j].destination);
      }
    };
    each([&](const Parcel *from, int) {
      ++head.particles;
      head.records += 1 + from->more();
    });
    lane.out.resize(sizeof(Head) + head.records * sizeof(Parcel) + head.particles * sizeof(int));
    std::memcpy(lane.out.data(), &head, sizeof(head));
    auto *to = reinterpret_cast<Parcel *>(lane.out.data() + sizeof(Head));
    auto *destination = reinterpret_cast<int *>(to + head.records);
    each([&](const Parcel *from, int rank) {
      to = std::copy_n(from, 1 + from->more(), to);
      *destination++ = rank;
    });
    MPI_Isend(lane.out.data(), mpi_count(lane.out.size()), MPI_BYTE, lane.partner, late_tag, comm_, &sends[i]);
  }
  std::array<double, 3> others{};
  for (auto &lane : lanes_) {
    MPI_Message message;
    MPI_Status status;
    int bytes;
    MPI_Mprobe(lane.partner, late_tag, comm_, &message, &status);
    MPI_Get_count(&status, MPI_BYTE, &bytes);
    lane.in.resize(bytes);
    MPI_Mrecv(lane.in.data(), bytes, MPI_BYTE, &message, MPI_STATUS_IGNORE);
    Head head;
    std::memcpy(&head, lane.in.data(), sizeof(head));
    others[0] += head.flights;
    others[1] += head.waiting;
    const auto *from = reinterpret_cast<const Parcel *>(lane.in.data() + sizeof(Head));
    const auto *destination = reinterpret_cast<const int *>(from + head.records);
    for (std::int64_t i = 0; i < head.particles; ++i, from += 1 + from->more())
      if (!put(boxes_[relay], from, destination[i])) spilled_.push_back({relay, destination[i], {from, from + 1 + from->more()}});
  }
  MPI_Waitall(mpi_count(sends.size()), sends.data(), MPI_STATUSES_IGNORE);
  post(boxes_[relay], 0);
  others[2] = !spilled_.empty();
  team_->sum(others);
  for (int i = 0; i < 2; ++i) sums[i] += others[i];
  sums[2] = others[2];
}
} // namespace ps
