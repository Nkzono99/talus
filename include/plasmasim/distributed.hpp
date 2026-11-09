#pragma once
#include "types.hpp"
#include <algorithm>
#include <type_traits>

namespace ps {
// Counts and displacements are records, not bytes. A record may span any
// trivially-copyable homogeneous-cluster wire layout, including its padding.
template <class T> class MpiRecord {
  MPI_Datatype type_ = MPI_DATATYPE_NULL;
public:
  MpiRecord() {
    static_assert(std::is_trivially_copyable<T>::value, "MPI record must be POD");
    MPI_Type_contiguous(mpi_count(sizeof(T)), MPI_BYTE, &type_);
    MPI_Type_commit(&type_);
  }
  ~MpiRecord() { MPI_Type_free(&type_); }
  MpiRecord(const MpiRecord &) = delete;
  MpiRecord &operator=(const MpiRecord &) = delete;
  operator MPI_Datatype() const { return type_; }
};

// Bounded per-rank payloads; no gather of the global mesh. Intermediate send
// buckets are released before receiving, limiting the transient memory peak.
template <class T>
std::vector<T> exchange_records(std::vector<std::vector<T>> buckets, MPI_Comm comm) {
  static_assert(std::is_trivially_copyable<T>::value, "MPI record must be POD");
  const int size = mpi_count(buckets.size());
  if (size == 1)
    return std::move(buckets.front());
  std::vector<int> sc(size), rc(size), sd(size), rd(size);
  for (int r = 0; r < size; ++r)
    sc[r] = mpi_count(buckets[r].size());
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
  std::vector<T> send(ns);
  for (int r = 0; r < size; ++r)
    std::copy(buckets[r].begin(), buckets[r].end(), send.begin() + sd[r]);
  std::vector<std::vector<T>>().swap(buckets);
  std::vector<T> received(nr);
  const MpiRecord<T> record;
  MPI_Alltoallv(send.data(), sc.data(), sd.data(), record, received.data(), rc.data(), rd.data(),
                record, comm);
  return received;
}
} // namespace ps
