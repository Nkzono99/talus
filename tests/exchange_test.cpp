// The exchanges that every step needs, against what the ranks gave them: for every number of ranks that the test is
// started with, where all of them share a node and where groups of them count as nodes.
//
// Every rank can tell from common random numbers what the others give. So the rounds follow each other without any
// call that lets the ranks wait for one another, and a rank that reuses its memory too early changes what a late one
// reads.
#include "talus/flight_exchange.hpp"
#include "talus/parallel.hpp"
#include "talus/row_exchange.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <thread>

namespace {
using namespace ps;
using Choice = std::mt19937_64;
void check(bool ok, const std::string &what) { require(ok, "Verification failed: " + what); }
int below(Choice &rng, int end) { return static_cast<int>(rng() % static_cast<unsigned>(end)); }
bool one_in(Choice &rng, int number) { return below(rng, number) == 0; }
double fraction(Choice &rng) { return static_cast<double>(rng() >> 11) * 0x1p-53; }
std::uint64_t mixed(std::uint64_t x) {
  x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9u;
  x = (x ^ x >> 27) * 0x94d049bb133111ebu;
  return x ^ x >> 31;
}
int rank_in(MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);
  return rank;
}
int size_of(MPI_Comm comm) {
  int size;
  MPI_Comm_size(comm, &size);
  return size;
}
// Now and then a rank is late.
void dawdle(Choice &rng, int often = 6) {
  if (one_in(rng, often)) std::this_thread::sleep_for(std::chrono::microseconds(below(rng, 300)));
}

// Whole numbers, whose sums are exact in any order.
double share(int rank, PetscInt row, int round) {
  const auto number = (static_cast<std::uint64_t>(round) << 40) + (static_cast<std::uint64_t>(rank) << 20) + row;
  return static_cast<double>(mixed(number) % 2001) - 1000;
}
void check_rows(MPI_Comm comm, int rows, Choice &common, Choice &delay) {
  const int rank = rank_in(comm), size = size_of(comm);
  constexpr int heading = 3;
  const NodeMap map(comm, *team_of_node(comm));
  // The ranks of one node solve, each for rows from anywhere; or only one of them does.
  const auto &solvers = map.ranks[below(common, static_cast<int>(map.ranks.size()))];
  const bool alone = one_in(common, 3);
  const auto any = [&] { return solvers[below(common, static_cast<int>(solvers.size()))]; };
  const int one = any();
  std::vector<PetscInt> solved;
  for (int row = 0; row < rows; ++row)
    if ((alone ? one : any()) == rank) solved.push_back(row);
  std::shuffle(solved.begin(), solved.end(), delay);
  RowExchange exchange(comm, rows, solved, heading), node_sums(comm, rows);
  int round = 0;
  for (const double part : {.1, .3, 1., .02, .5}) {
    // Some ranks deal with no rows, others with all.
    std::vector<std::vector<PetscInt>> lists(size);
    std::vector<int> often_of(size);
    std::vector<std::vector<int>> place(size, std::vector<int>(rows, -1)); // of a row in the list of a rank
    for (int other = 0; other < size; ++other) {
      auto &list = lists[other];
      if (!one_in(common, 5))
        for (int row = 0; row < rows; ++row)
          if (fraction(common) < part) list.push_back(row);
      std::shuffle(list.begin(), list.end(), common);
      for (std::size_t i = 0; i < list.size(); ++i) place[other][list[i]] = static_cast<int>(i);
      often_of[other] = below(common, static_cast<int>(list.size()) + 1);
    }
    const auto &mine = lists[rank];
    const int count = static_cast<int>(mine.size()), often = often_of[rank];
    exchange.connect(mine, often);
    node_sums.connect(mine, often);
    const auto total = [&](PetscInt row, bool all) {
      double sum = 0;
      for (int other = 0; other < size; ++other)
        if (const int at = place[other][row]; at >= 0 && (all || at < often_of[other])) sum += share(other, row, round);
      return sum;
    };
    for (int turn = 0; turn < (rows > 5000 ? 8 : 24); ++turn) {
      ++round;
      const bool all = one_in(common, 3), solution = !one_in(common, 3);
      // What a rank has beyond the first rows does not count in this round.
      std::vector<double> shares;
      for (int i = 0; i < count; ++i) shares.push_back(all || i < often ? share(rank, mine[i], round) : 1e6);
      dawdle(delay);
      exchange.give(shares.data(), all);
      shares.assign(count, 1e7); // they are free again
      dawdle(delay);
      if (!solved.empty()) {
        std::vector<double> sums(solved.size(), -1);
        exchange.add(sums.data());
        for (std::size_t i = 0; i < solved.size(); ++i)
          check(sums[i] == total(solved[i], all), "sum of the shares in a row");
      }
      dawdle(delay);
      if (!solution) {
        exchange.pass();
        continue;
      }
      const auto value = [&](PetscInt row) { return 1000. * row + round; };
      const auto of_all = [&](int i) { return -1. - i - 10 * round; };
      if (!solved.empty()) {
        std::vector<double> given;
        std::array<double, heading> head;
        for (const auto row : solved) given.push_back(value(row));
        for (int i = 0; i < heading; ++i) head[i] = of_all(i);
        exchange.hand_out(given.data(), head.data());
      }
      dawdle(delay);
      std::vector<double> taken(count);
      std::array<double, heading> head{};
      exchange.take(taken.data(), head.data());
      for (int i = 0; i < count; ++i) check(taken[i] == value(mine[i]), "solution at a row");
      for (int i = 0; i < heading; ++i) check(head[i] == of_all(i), "numbers that come with the solution");
      if (one_in(common, 3)) continue;
      ++round;
      std::vector<double> values;
      for (const auto row : mine) values.push_back(share(rank, row, round));
      dawdle(delay);
      node_sums.sum(values.data());
      for (int i = 0; i < count; ++i) check(values[i] == total(mine[i], true), "sums over the ranks in place");
    }
  }
}

// A particle that visits some ranks: its number tells the way, and what its records have to be.
struct Traveler {
  std::uint64_t number;
  int stop; // on its way
};
struct World {
  int size;
  std::vector<std::vector<char>> target, near; // by rank and other rank
  World(int ranks, Choice &common) : size(ranks), target(ranks, std::vector<char>(ranks)), near(target) {
    for (int a = 0; a < size; ++a)
      for (int b = 0; b < size; ++b) {
        target[a][b] = a != b && (b == (a + 1) % size || !one_in(common, 3));
        near[a][b] = target[a][b] && one_in(common, 2);
      }
  }
  FlightNeighbors neighbors(int rank) const {
    FlightNeighbors found;
    for (int other = 0; other < size; ++other) {
      if (target[rank][other]) found.targets.push_back(other);
      if (target[other][rank]) found.sources.push_back(other);
      if (near[rank][other]) found.near_targets.push_back(other);
      if (near[other][rank]) found.near_sources.push_back(other);
    }
    return found;
  }
  static int stops(std::uint64_t number) { return 1 + static_cast<int>(mixed(number) % 4); }
  int next(const Traveler &t, int rank) const { // one of the targets
    int other = static_cast<int>(mixed(t.number * 8 + t.stop) % size);
    while (!target[rank][other]) other = (other + 1) % size;
    return other;
  }
};
std::array<Parcel, 3> records_of(const Traveler &t) {
  std::array<Parcel, 3> records{};
  const int more = static_cast<int>(mixed(t.number + t.stop) % 3);
  for (int k = 0; k <= more; ++k) {
    auto &r = records[k];
    for (int d = 0; d < 3; ++d) {
      r.x[d] = static_cast<double>(t.number) + d + 10 * k;
      r.v[d] = -r.x[d] - t.stop;
    }
    r.weight = 1 + k;
    r.record.id = t.number;
    r.record.end_kick = .25 * t.stop;
    r.tag = Parcel::make_tag(t.stop, k, 3 + k, more - k);
  }
  return records;
}
struct Journey {
  std::vector<std::array<std::uint64_t, 2>> arrived; // number and stop, in their order
};
// Of all exchanges but the first ones of the steps: the flights that arrived here, and those of all ranks as told.
struct Record {
  std::vector<std::uint64_t> here, told;
};
// numbers: of the travelers that set out, by rank.
Journey travel(FlightExchange &exchange, const World &world, MPI_Comm comm,
               const std::vector<std::vector<std::uint64_t>> &numbers, int patience, Record &record, Choice &delay) {
  const int rank = rank_in(comm), size = world.size;
  Journey journey;
  std::uint64_t expected = 0, expected_sum = 0, present = 0, present_sum = 0; // at the ends of their ways
  for (int start = 0; start < size; ++start)
    for (const auto number : numbers[start]) {
      int at = start;
      for (Traveler t{number, 0}; t.stop < World::stops(number); ++t.stop) at = world.next(t, at);
      if (at != rank) continue;
      ++expected;
      expected_sum += mixed(number);
    }
  std::vector<Traveler> under_way;
  const auto send = [&](const Traveler &t) {
    const auto records = records_of(t);
    exchange.push(records.data(), world.next(t, rank));
  };
  const auto arrive = [&](const Parcel *records) {
    const Traveler t{records->record.id, ParticleStore::cell_of(records->tag)};
    const auto its = records_of(t);
    check(records->more() == its[0].more(), "number of records of a particle");
    for (int k = 0; k <= its[0].more(); ++k)
      check(records[k].x == its[k].x && records[k].v == its[k].v && records[k].weight == its[k].weight &&
                records[k].tag == its[k].tag && records[k].record.id == t.number &&
                records[k].record.end_kick == its[k].record.end_kick,
            "record of a particle from another rank");
    journey.arrived.push_back({t.number, static_cast<std::uint64_t>(t.stop)});
    if (t.stop + 1 < World::stops(t.number)) under_way.push_back({t.number, t.stop + 1});
    else {
      ++present;
      present_sum += mixed(t.number);
    }
    dawdle(delay, 400);
  };
  const auto go_on = [&] {
    for (const auto &t : under_way) send(t);
    under_way.clear();
  };
  exchange.connect(world.neighbors(rank), comm);
  bool refused = false;
  try {
    exchange.push(records_of({1, 0}).data(), rank);
  } catch (const std::exception &) {
    refused = true;
  }
  check(refused, "a flight to a rank that is no neighbor is refused");
  for (const auto number : numbers[rank]) send({number, 0});
  dawdle(delay);
  exchange.start();
  dawdle(delay);
  exchange.receive(arrive);
  go_on();
  exchange.complete();
  for (int turn = 0;; ++turn) {
    dawdle(delay);
    const auto before = journey.arrived.size();
    const auto left = exchange.pass_on(turn < patience && turn % size == rank, arrive);
    record.here.push_back(journey.arrived.size() - before);
    record.told.push_back(left.flights);
    check(left.waiting == (turn < patience), "whether a rank waits");
    go_on();
    if (left.flights == 0 && !left.waiting) break;
  }
  check(exchange.empty(), "nothing left in an exchange");
  check(present == expected && present_sum == expected_sum, "particles at the ends of their ways");
  return journey;
}
void check_flights(MPI_Comm comm, Choice &common, Choice &delay) {
  const int size = size_of(comm);
  std::array<FlightExchange, 2> exchanges; // for the same journeys
  Record record;
  std::uint64_t next = 1;
  for (int world_number = 0; world_number < 2; ++world_number) {
    const World world(size, common);
    // More than the boxes hold at first; then little; then more than they have grown to.
    for (const int most : {0, 40, 4000, 7, 9000, 300, 40, 40, 7, 40, 300, 40}) {
      std::vector<std::vector<std::uint64_t>> numbers(size);
      for (auto &its : numbers) {
        its.resize(size > 1 && most > 0 && !one_in(common, 4) ? below(common, most) : 0);
        for (auto &number : its) number = next++;
      }
      const int patience = below(common, 4);
      const auto first = travel(exchanges[0], world, comm, numbers, patience, record, delay);
      const auto second = travel(exchanges[1], world, comm, numbers, patience, record, delay);
      check(first.arrived == second.arrived, "order of the particles from other ranks");
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, record.here.data(), static_cast<int>(record.here.size()), MPI_UINT64_T, MPI_SUM, comm);
  check(record.here == record.told, "number of flights that an exchange tells");
}
// A rank that waits in common memory still lets MPI carry its messages: the rank that it waits for may need them first.
void check_waiting(MPI_Comm comm) {
  const auto team = team_of_node(comm);
  const int rank = team->rank();
  if (team->size() < 2) return;
  // Letters of all sizes, and more of them than MPI takes over at once.
  constexpr int letters = 3000, sizes = 19;
  const auto length = [](int letter) { return 1 << letter % sizes; };
  std::vector<char> text(rank < 2 ? length(sizes - 1) : 0);
  std::vector<MPI_Request> requests;
  if (rank == 0)
    for (int i = 0; i < letters; ++i)
      MPI_Isend(text.data(), length(i), MPI_BYTE, 1, 0, team->comm(), &requests.emplace_back());
  if (rank == 1) {
    const auto now = [] { return std::chrono::steady_clock::now(); };
    for (int i = 0; i < letters; ++i) {
      MPI_Request request;
      MPI_Irecv(text.data(), length(i), MPI_BYTE, 0, 0, team->comm(), &request);
      const auto end = now() + std::chrono::seconds(20);
      int done = 0;
      while (!done && now() < end) MPI_Test(&request, &done, MPI_STATUS_IGNORE);
      check(done, "messages move while their sender waits in common memory");
    }
  }
  team->barrier();
  MPI_Waitall(mpi_count(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
}
} // namespace

int main(int argc, char **argv) {
  MpiRuntime runtime(argc, argv);
  if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
  const auto comm = PETSC_COMM_WORLD;
  const int rank = rank_in(comm), size = size_of(comm);
  try {
    for (const int group : {0, 1, 2, 3}) {
      if (group >= size) continue;
      setenv("TALUS_RANKS_PER_NODE", std::to_string(group).c_str(), 1);
      Choice common(100 + group), delay(mixed(1000 * (rank + 1) + group)); // the same for all ranks, and not
      check_waiting(comm);
      for (const int rows : {1, 3, 50, 2000, 20000}) check_rows(comm, rows, common, delay);
      check_flights(comm, common, delay);
    }
    MPI_Barrier(comm);
    if (rank == 0) std::cout << "PASS exchanges on " << size << " ranks\n";
  } catch (const std::exception &e) {
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(comm, 1);
  }
  PetscFinalize();
  return 0;
}
