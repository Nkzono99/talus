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

// All ranks receive the same records; payload sizes/displacements are never bytes.
template <class T> std::vector<T> allgather_records(const std::vector<T> &local, MPI_Comm comm) {
  int size;
  MPI_Comm_size(comm, &size);
  const int count = mpi_count(local.size());
  std::vector<int> counts(size), offsets(size);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
  std::size_t total = 0;
  for (int r = 0; r < size; ++r) {
    offsets[r] = mpi_count(total);
    total += counts[r];
  }
  mpi_count(total);
  std::vector<T> all(total);
  const MpiRecord<T> record;
  MPI_Allgatherv(local.data(), count, record, all.data(), counts.data(), offsets.data(), record, comm);
  return all;
}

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
// Records for neighboring ranks. Every exchange carries one message to each target and one from each
// source, empty or not, so that no global step has to tell who has something for whom. The records
// arrive in the order of the sources, and of the pushes within a source.
template <class T> class NeighborExchange {
  static_assert(std::is_trivially_copyable<T>::value, "MPI record must be POD");
  static constexpr int tag = 1;
  MPI_Comm comm_ = MPI_COMM_NULL;
  std::vector<int> targets_, sources_, slot_;  // slot_[rank] is the index of a target, or -1
  std::vector<std::vector<T>> queued_, sent_; // by target; the buffers keep their capacity
  std::vector<MPI_Request> sends_;

public:
  // Collective in effect: a is a target of b where b is a source of a.
  void connect(const std::vector<int> &targets, const std::vector<int> &sources, MPI_Comm comm) {
    if (comm == comm_ && targets == targets_ && sources == sources_) return;
    require(empty() && sends_.empty(), "Neighbors changed during an exchange");
    int size;
    MPI_Comm_size(comm, &size);
    comm_ = comm;
    targets_ = targets;
    sources_ = sources;
    slot_.assign(size, -1);
    for (std::size_t i = 0; i < targets.size(); ++i) slot_.at(targets[i]) = static_cast<int>(i);
    queued_.assign(targets.size(), {});
    sent_.assign(targets.size(), {});
  }
  void push(const T &record, int destination) {
    require(destination >= 0 && static_cast<std::size_t>(destination) < slot_.size() && slot_[destination] >= 0,
            "Record for a rank that is no neighbor");
    queued_[slot_[destination]].push_back(record);
  }
  bool empty() const {
    return std::all_of(queued_.begin(), queued_.end(), [](const auto &records) { return records.empty(); });
  }
  // Send what is queued; the queue is empty again.
  void start() {
    require(sends_.empty(), "The previous exchange is not complete");
    queued_.swap(sent_);
    sends_.resize(targets_.size());
    const MpiRecord<T> type;
    for (std::size_t i = 0; i < targets_.size(); ++i) {
      queued_[i].clear();
      MPI_Isend(sent_[i].data(), mpi_count(sent_[i].size()), type, targets_[i], tag, comm_, &sends_[i]);
    }
  }
  void receive(std::vector<T> &records) {
    const MpiRecord<T> type;
    std::vector<MPI_Message> messages(sources_.size());
    std::vector<int> counts(sources_.size());
    std::size_t total = 0;
    for (std::size_t i = 0; i < sources_.size(); ++i) {
      MPI_Status status;
      MPI_Mprobe(sources_[i], tag, comm_, &messages[i], &status);
      MPI_Get_count(&status, type, &counts[i]);
      total += counts[i];
    }
    records.resize(total);
    std::vector<MPI_Request> requests(sources_.size());
    auto *next = records.data();
    for (std::size_t i = 0; i < sources_.size(); ++i) {
      MPI_Imrecv(next, counts[i], type, &messages[i], &requests[i]);
      next += counts[i];
    }
    MPI_Waitall(mpi_count(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  // Wait until the other side has taken what was sent.
  void complete() {
    MPI_Waitall(mpi_count(sends_.size()), sends_.data(), MPI_STATUSES_IGNORE);
    sends_.clear();
  }
};
} // namespace ps
