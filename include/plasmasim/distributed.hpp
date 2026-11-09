#pragma once
#include "types.hpp"
#include <algorithm>
#include <type_traits>

namespace ps {
// Bounded per-rank payloads; no gather of the global mesh. Intermediate send
// buckets are released before receiving, limiting the transient memory peak.
template <class T>
std::vector<T> exchange_records(std::vector<std::vector<T>> buckets, MPI_Comm comm) {
  static_assert(std::is_trivially_copyable<T>::value, "MPI record must be POD");
  const int size = mpi_count(buckets.size());
  std::vector<int> sc(size), rc(size), sd(size), rd(size);
  for (int r = 0; r < size; ++r)
    sc[r] = mpi_count(buckets[r].size() * sizeof(T));
  MPI_Alltoall(sc.data(), 1, MPI_INT, rc.data(), 1, MPI_INT, comm);
  std::size_t ns = 0, nr = 0;
  for (int r = 0; r < size; ++r) {
    sd[r] = mpi_count(ns);
    rd[r] = mpi_count(nr);
    ns += sc[r];
    nr += rc[r];
  }
  mpi_count(ns);
  mpi_count(nr);
  std::vector<T> send(ns / sizeof(T));
  for (int r = 0; r < size; ++r)
    std::copy(buckets[r].begin(), buckets[r].end(), send.begin() + sd[r] / sizeof(T));
  std::vector<std::vector<T>>().swap(buckets);
  std::vector<T> received(nr / sizeof(T));
  MPI_Alltoallv(send.data(), sc.data(), sd.data(), MPI_BYTE, received.data(), rc.data(), rd.data(),
                MPI_BYTE, comm);
  return received;
}
} // namespace ps
