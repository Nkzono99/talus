#include "talus/flight_exchange.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <cstring>
#include <numeric>

namespace ps {
namespace {
enum { first_tag = 1, late_tag = 2 };
// Begins a message from one node to another one. The destinations of the particles follow, and then their records.
struct Head {
  double flights, waiting; // on the whole node
  std::int64_t particles, records;
};
constexpr std::size_t page = 4096;
} // namespace

std::unique_ptr<NodeTeam> team_of_node(MPI_Comm comm, int most) {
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

void FlightExchange::connect(const FlightNeighbors &neighbors, MPI_Comm comm) {
  started_ = false;
  if (comm == comm_ && neighbors == neighbors_) return;
  require(empty() && sends_.empty(), "Neighbors changed during an exchange");
  if (comm != comm_) {
    comm_ = comm;
    memory_ = nullptr;
    team_ = team_of_node(comm, most_);
    map_ = std::make_unique<NodeMap>(comm, *team_);
    round_ = turn_ = 0;
    allocate(1024, 256);
    // Of the messages to and from the other nodes each rank of this node takes about as many.
    const auto place = [&](int node, int other) {
      const int others = static_cast<int>(map_->ranks.size()) - 1, size = static_cast<int>(map_->ranks[node].size());
      const int k = other - (other > node);
      return others <= size ? k * size / others : k % size;
    };
    relays_.clear();
    partners_.clear();
    for (int other = 0; other < static_cast<int>(map_->ranks.size()); ++other) {
      if (other == map_->node) continue;
      const int mine = place(map_->node, other);
      if (std::find(relays_.begin(), relays_.end(), mine) == relays_.end()) relays_.push_back(mine);
      if (mine == team_->rank()) partners_.emplace_back(other, map_->ranks[other][place(other, map_->node)]);
    }
    std::sort(relays_.begin(), relays_.end());
  }
  neighbors_ = neighbors;
  way_.assign(map_->node_of.size(), afterwards);
  beside_sources_.clear();
  message_targets_.clear();
  message_sources_.clear();
  for (int rank : neighbors.targets)
    if (map_->node_of.at(rank) == map_->node) way_[rank] = beside;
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
  stride_ = (stride_ + page - 1) / page * page;
  // Each rank's part begins a page, which comes to lie near this rank with its first use.
  void *memory = team_->allocate<char>(stride_ * team_->size() + page);
  std::size_t space = stride_ * team_->size() + page;
  memory_ = static_cast<char *>(std::align(page, stride_ * team_->size(), memory, space));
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
  require(destination >= 0 && static_cast<std::size_t>(destination) < way_.size(), "Invalid destination of a flight");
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
  std::vector<std::vector<char>> messages(partners_.size());
  std::vector<MPI_Request> sends(partners_.size());
  std::array<double, 3> others{};
  for (std::size_t i = 0; i < partners_.size(); ++i) {
    const auto [node, partner] = partners_[i];
    Head head{sums[0], sums[1], 0, 0};
    std::vector<int> destinations;
    std::vector<Parcel> records;
    for (int place = 0; sums[0] > 0 && place < team_->size(); ++place) {
      const auto &slip = slips(late(), place)[team_->size() + node];
      for (auto j = slip.first; j < slip.first + slip.count; ++j) {
        const auto &entry = entries(late(), place)[j];
        const auto *from = parcels(late(), place) + entry.at;
        destinations.push_back(entry.destination);
        records.insert(records.end(), from, from + 1 + from->more());
      }
    }
    head.particles = static_cast<std::int64_t>(destinations.size());
    head.records = static_cast<std::int64_t>(records.size());
    auto &message = messages[i];
    message.resize(sizeof(Head) + destinations.size() * sizeof(int) + records.size() * sizeof(Parcel));
    auto *to = message.data();
    const auto add = [&](const void *from, std::size_t bytes) {
      if (bytes > 0) std::memcpy(to, from, bytes);
      to += bytes;
    };
    add(&head, sizeof(head));
    add(destinations.data(), destinations.size() * sizeof(int));
    add(records.data(), records.size() * sizeof(Parcel));
    MPI_Isend(message.data(), mpi_count(message.size()), MPI_BYTE, partner, late_tag, comm_, &sends[i]);
  }
  for (const auto &[node, partner] : partners_) {
    MPI_Message handle;
    MPI_Status status;
    int bytes;
    MPI_Mprobe(partner, late_tag, comm_, &handle, &status);
    MPI_Get_count(&status, MPI_BYTE, &bytes);
    std::vector<char> message(bytes);
    MPI_Mrecv(message.data(), bytes, MPI_BYTE, &handle, MPI_STATUS_IGNORE);
    Head head;
    std::memcpy(&head, message.data(), sizeof(head));
    others[0] += head.flights;
    others[1] += head.waiting;
    const char *destination = message.data() + sizeof(head), *from = destination + head.particles * sizeof(int);
    std::vector<Parcel> records(head.records);
    if (head.records > 0) std::memcpy(static_cast<void *>(records.data()), from, head.records * sizeof(Parcel));
    for (std::size_t at = 0; at < records.size(); at += 1 + records[at].more(), destination += sizeof(int)) {
      int rank;
      std::memcpy(&rank, destination, sizeof(rank));
      if (!put(boxes_[relay], &records[at], rank))
        spilled_.push_back({relay, rank, {&records[at], &records[at] + 1 + records[at].more()}});
    }
  }
  MPI_Waitall(mpi_count(sends.size()), sends.data(), MPI_STATUSES_IGNORE);
  post(boxes_[relay], 0);
  others[2] = !spilled_.empty();
  team_->sum(others);
  for (int i = 0; i < 2; ++i) sums[i] += others[i];
  sums[2] = others[2];
}
} // namespace ps
