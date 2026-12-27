// The exchanges that every step needs, against what the ranks gave them: for every number of ranks that the test is
// started with, where all of them share a node and where groups of them count as nodes.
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
void dawdle(Choice &rng) {
  if (rng() % 6 == 0) std::this_thread::sleep_for(std::chrono::microseconds(below(rng, 300)));
}

// Whole numbers, whose sums are exact in any order.
void check_rows(MPI_Comm comm, int rows, Choice &common, Choice &own, Choice &delay) {
  const int rank = rank_in(comm);
  constexpr int heading = 3;
  const NodeMap map(comm, *team_of_node(comm));
  // The ranks of one node solve, each for rows from anywhere.
  const auto &solvers = map.ranks[below(common, static_cast<int>(map.ranks.size()))];
  std::vector<PetscInt> solved;
  for (int row = 0; row < rows; ++row)
    if (solvers[below(common, static_cast<int>(solvers.size()))] == rank) solved.push_back(row);
  std::shuffle(solved.begin(), solved.end(), own);
  RowExchange exchange(comm, rows, solved, heading), node_sums(comm, rows);
  for (int turn = 0; turn < 5; ++turn) {
    // Some ranks deal with no rows, others with all.
    const double part = std::array<double, 5>{.1, .3, 1, .02, .5}[turn];
    std::vector<PetscInt> mine;
    if (below(own, 5) > 0)
      for (int row = 0; row < rows; ++row)
        if (fraction(own) < part) mine.push_back(row);
    std::shuffle(mine.begin(), mine.end(), own);
    const int count = static_cast<int>(mine.size()), often = below(own, count + 1);
    exchange.connect(mine, often);
    node_sums.connect(mine, often);
    const auto some = [&](int number) {
      std::vector<double> values(count);
      for (int i = 0; i < number; ++i) values[i] = below(own, 2001) - 1000;
      return values;
    };
    const auto totals = [&](const std::vector<double> &shares) {
      std::vector<double> sums(rows);
      for (int i = 0; i < count; ++i) sums[mine[i]] += shares[i];
      MPI_Allreduce(MPI_IN_PLACE, sums.data(), rows, MPI_DOUBLE, MPI_SUM, comm);
      return sums;
    };
    for (int round = 0; round < 8; ++round) {
      const bool all = below(common, 3) == 0, solution = below(common, 4) > 0;
      auto shares = some(all ? count : often);
      const auto expected = totals(shares);
      // What a rank has beyond the first rows does not count in this round.
      for (int i = all ? count : often; i < count; ++i) shares[i] = 1e6;
      dawdle(delay);
      exchange.give(shares.data(), all);
      if (!solved.empty()) {
        std::vector<double> sums(solved.size(), -1);
        exchange.add(sums.data());
        for (std::size_t i = 0; i < solved.size(); ++i)
          check(sums[i] == expected[solved[i]], "sum of the shares in a row");
      }
      dawdle(delay);
      if (!solution) {
        exchange.pass();
        continue;
      }
      const auto value = [&](PetscInt row) { return 1000. * row + 10 * turn + round; };
      const auto of_all = [&](int i) { return -1. - i - 10 * round; };
      if (!solved.empty()) {
        std::vector<double> given;
        std::array<double, heading> head;
        for (const auto row : solved) given.push_back(value(row));
        for (int i = 0; i < heading; ++i) head[i] = of_all(i);
        exchange.hand_out(given.data(), head.data());
      }
      std::vector<double> taken(count);
      std::array<double, heading> head{};
      exchange.take(taken.data(), head.data());
      for (int i = 0; i < count; ++i) check(taken[i] == value(mine[i]), "solution at a row");
      for (int i = 0; i < heading; ++i) check(head[i] == of_all(i), "numbers that come with the solution");
      dawdle(delay);
      auto values = some(count);
      const auto sums = totals(values);
      node_sums.sum(values.data());
      for (int i = 0; i < count; ++i) check(values[i] == sums[mine[i]], "sums over the ranks in place");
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
        target[a][b] = a != b && below(common, 3) > 0;
        near[a][b] = target[a][b] && below(common, 2) > 0;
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
  // Mostly a target, at times any other rank.
  int next(const Traveler &t, int rank) const {
    const auto draw = mixed(t.number * 8 + t.stop);
    const int start = static_cast<int>(draw % size);
    for (int i = 0; draw % 7 > 0 && i < size; ++i)
      if (target[rank][(start + i) % size]) return (start + i) % size;
    return start != rank ? start : (rank + 1) % size;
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
Journey travel(FlightExchange &exchange, const World &world, MPI_Comm comm, const std::vector<std::uint64_t> &numbers,
               int patience, Choice &delay) {
  const int rank = rank_in(comm), size = world.size;
  Journey journey;
  std::vector<std::uint64_t> expected(2 * size), present(2 * size);
  for (const auto number : numbers) {
    int at = rank;
    for (Traveler t{number, 0}; t.stop < World::stops(number); ++t.stop) at = world.next(t, at);
    ++expected[2 * at];
    expected[2 * at + 1] += mixed(number);
  }
  MPI_Allreduce(MPI_IN_PLACE, expected.data(), 2 * size, MPI_UINT64_T, MPI_SUM, comm);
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
      ++present[2 * rank];
      present[2 * rank + 1] += mixed(t.number);
    }
  };
  const auto go_on = [&] {
    for (const auto &t : under_way) send(t);
    under_way.clear();
  };
  exchange.connect(world.neighbors(rank), comm);
  for (const auto number : numbers) send({number, 0});
  dawdle(delay);
  exchange.start();
  dawdle(delay);
  exchange.receive(arrive);
  go_on();
  exchange.complete();
  for (int turn = 0;; ++turn) {
    dawdle(delay);
    const bool waits = turn < patience && turn % size == rank;
    const auto before = journey.arrived.size();
    const auto left = exchange.pass_on(waits, arrive);
    std::array<std::uint64_t, 2> all{journey.arrived.size() - before, waits};
    MPI_Allreduce(MPI_IN_PLACE, all.data(), 2, MPI_UINT64_T, MPI_SUM, comm);
    check(left.flights == all[0] && left.waiting == (all[1] > 0), "what an exchange tells about all ranks");
    go_on();
    if (left.flights == 0 && !left.waiting) break;
  }
  check(exchange.empty(), "nothing left in an exchange");
  MPI_Allreduce(MPI_IN_PLACE, present.data(), 2 * size, MPI_UINT64_T, MPI_SUM, comm);
  check(present == expected, "particles at the ends of their ways");
  return journey;
}
void check_flights(MPI_Comm comm, Choice &common, Choice &own, Choice &delay) {
  const int rank = rank_in(comm), size = size_of(comm);
  std::array<FlightExchange, 2> exchanges; // for the same journeys
  std::uint64_t next = 1 + (static_cast<std::uint64_t>(rank) << 32);
  for (int world_number = 0; world_number < 2; ++world_number) {
    const World world(size, common);
    // More than the boxes hold at first; then little; then more than they have grown to.
    for (const int most : {0, 40, 4000, 7, 9000, 300}) {
      std::vector<std::uint64_t> numbers(size > 1 && most > 0 ? below(own, most) : 0);
      for (auto &number : numbers) number = next++;
      const int patience = below(common, 4);
      const auto first = travel(exchanges[0], world, comm, numbers, patience, delay);
      const auto second = travel(exchanges[1], world, comm, numbers, patience, delay);
      check(first.arrived == second.arrived, "order of the particles from other ranks");
    }
  }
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
      Choice common(100 + group), own(1000 * (rank + 1) + group), delay(mixed(rank + 1));
      for (const int rows : {1, 3, 50, 2000, 20000}) check_rows(comm, rows, common, own, delay);
      check_flights(comm, common, own, delay);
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
