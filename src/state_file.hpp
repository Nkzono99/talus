#pragma once
#include "talus/types.hpp"
#include <hdf5.h>

namespace ps {
// Prints the message and aborts all ranks: an exception on one rank would leave the others in a
// collective HDF5 call.
[[noreturn]] void io_abort(MPI_Comm, const std::string &message);
void hcheck(herr_t result, const std::string &what);
hid_t hid(hid_t id, const std::string &what);
// Use only around local work, at a point that every rank is guaranteed to reach.
template <class F> void collective_local(MPI_Comm comm, F work) {
  std::string message;
  try {
    work();
  } catch (const std::exception &e) {
    message = e.what();
  } catch (...) {
    message = "Unknown local I/O exception";
  }
  int failed = !message.empty(), any = 0;
  MPI_Allreduce(&failed, &any, 1, MPI_INT, MPI_MAX, comm);
  if (any)
    io_abort(comm, message.empty() ? "Another rank failed in the collective I/O phase" : message);
}
// The rows of a distributed dataset that this rank holds.
struct Rows {
  hsize_t total = 0, first = 0, count = 0;
  Rows times(hsize_t n) const { return {n * total, n * first, n * count}; }
};
// A checkpoint opened by all ranks, either to be written from scratch or to be read. All functions
// are collective. Datasets hold double, int, unsigned char, or 64-bit integers.
class StateFile {
public:
  const MPI_Comm comm;
  const bool writing;
  int rank = 0, size = 1;
  StateFile(const std::string &path, MPI_Comm, bool write);
  ~StateFile();
  StateFile(const StateFile &) = delete;
  StateFile &operator=(const StateFile &) = delete;
  void close();
  void group(const std::string &name);
  bool has(const std::string &name) const; // an absolute path, at most one group deep
  std::vector<hsize_t> shape(const std::string &name) const;
  // Transfers the rows of a distributed dataset, in the direction of the file.
  template <class T> void array(const std::string &name, std::vector<T> &data, const Rows &, hsize_t width = 1);
  // Transfers a small dataset: rank 0 writes it, every rank reads all of it.
  template <class T> void metadata(const std::string &name, std::vector<T> &data);
  void string(const std::string &name, std::string &value);
  template <class T> std::vector<T> read(const std::string &name, const Rows &rows, hsize_t width = 1) {
    std::vector<T> data;
    array(name, data, rows, width);
    return data;
  }
  // Writes getter(row, column), or getter(row) for a single column; row counts from this rank's first.
  template <class T, class Getter>
  void write(const std::string &name, const Rows &rows, hsize_t width, Getter getter) {
    std::vector<T> data;
    data.reserve(rows.count * width);
    for (hsize_t i = 0; i < rows.count; ++i)
      for (hsize_t j = 0; j < width; ++j) data.push_back(getter(i, j));
    array(name, data, rows, width);
  }
  template <class T, class Getter> void write(const std::string &name, const Rows &rows, Getter getter) {
    write<T>(name, rows, 1, [&](auto i, auto) { return getter(i); });
  }

private:
  hid_t file = -1, transfer = -1;
};
// The .xdmf manifest beside a state, which lets ParaView open it. Rank 0 only.
void write_xdmf(const std::string &path, hsize_t cells, hsize_t faces, hsize_t particles, double time,
                std::size_t ema_species);
} // namespace ps
