#include "state_file.hpp"
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <type_traits>

namespace ps {
void io_abort(MPI_Comm comm, const std::string &message) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  std::cerr << "talus collective I/O rank " << rank << ": " << message << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 1); // also ends the programs that receive data
  std::abort();
}
void hcheck(herr_t result, const std::string &what) {
  require(result >= 0, "HDF5: " + what);
}
hid_t hid(hid_t id, const std::string &what) {
  require(id >= 0, "HDF5: " + what);
  return id;
}
namespace {
// Native in memory, little-endian in the file.
struct TypePair {
  hid_t memory, file;
};
template <class T> TypePair types() {
  if constexpr (std::is_same_v<T, double>) return {H5T_NATIVE_DOUBLE, H5T_IEEE_F64LE};
  else if constexpr (std::is_same_v<T, std::int64_t>) return {H5T_NATIVE_INT64, H5T_STD_I64LE};
  else if constexpr (std::is_same_v<T, std::uint64_t>) return {H5T_NATIVE_UINT64, H5T_STD_U64LE};
  else if constexpr (std::is_same_v<T, int>) return {H5T_NATIVE_INT, H5T_STD_I32LE};
  else {
    static_assert(std::is_same_v<T, unsigned char>, "Unsupported dataset type");
    return {H5T_NATIVE_UCHAR, H5T_STD_U8LE};
  }
}
template <class T> void require_finite(const std::vector<T> &data, const std::string &name) {
  if constexpr (std::is_same_v<T, double>)
    for (double value : data)
      if (!is_finite(value)) throw std::runtime_error("Nonfinite checkpoint dataset " + name);
}
} // namespace

StateFile::StateFile(const std::string &path, MPI_Comm communicator, bool write)
    : comm(communicator), writing(write) {
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  hid_t access = hid(H5Pcreate(H5P_FILE_ACCESS), "file access");
  hcheck(H5Pset_fapl_mpio(access, comm, MPI_INFO_NULL), "MPI file access");
  hcheck(H5Pset_all_coll_metadata_ops(access, 1), "collective metadata reads");
  hcheck(H5Pset_coll_metadata_write(access, 1), "collective metadata writes");
  file = hid(write ? H5Fcreate(path.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, access)
                   : H5Fopen(path.c_str(), H5F_ACC_RDONLY, access),
             path);
  hcheck(H5Pclose(access), "close access property");
  transfer = hid(H5Pcreate(H5P_DATASET_XFER), "transfer");
  hcheck(H5Pset_dxpl_mpio(transfer, H5FD_MPIO_COLLECTIVE), "collective data transfer");
  if (write)
    for (const auto *name : {"configuration", "run", "partition", "cells", "nodes", "particles", "surface"})
      group(name);
}
StateFile::~StateFile() {
  // H5Fclose is collective. Unwinding into it can deadlock before the outer
  // handler gets to print the original exception and abort the communicator.
  if (std::uncaught_exceptions())
    return;
  if (transfer >= 0)
    H5Pclose(transfer);
  if (file >= 0)
    H5Fclose(file);
}
void StateFile::close() {
  hcheck(H5Pclose(transfer), "close transfer");
  transfer = -1;
  hcheck(H5Fclose(file), "close file");
  file = -1;
}
void StateFile::group(const std::string &name) {
  const auto id = hid(H5Gcreate2(file, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name);
  hcheck(H5Gclose(id), "close group");
}
bool StateFile::has(const std::string &name) const {
  const auto exists = [&](const std::string &path) {
    const htri_t result = H5Lexists(file, path.c_str(), H5P_DEFAULT);
    hcheck(result, "presence of " + path);
    return result > 0;
  };
  // H5Lexists fails, rather than answering no, where the group itself is missing.
  const auto parent = name.substr(0, name.rfind('/'));
  return (parent.empty() || exists(parent)) && exists(name);
}
std::vector<hsize_t> StateFile::shape(const std::string &name) const {
  auto dataset = hid(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name);
  auto space = hid(H5Dget_space(dataset), name);
  int n = H5Sget_simple_extent_ndims(space);
  require(n > 0 && n <= 2, "Unsupported dataset dimensions: " + name);
  std::vector<hsize_t> dims(n);
  hcheck(H5Sget_simple_extent_dims(space, dims.data(), nullptr), name);
  hcheck(H5Sclose(space), name);
  hcheck(H5Dclose(dataset), name);
  return dims;
}
template <class T>
void StateFile::array(const std::string &name, std::vector<T> &data, const Rows &rows, hsize_t width) {
  collective_local(comm, [&] {
    require(width > 0 && rows.first <= rows.total && rows.count <= rows.total - rows.first,
            "Invalid hyperslab " + name);
    if (!writing) return;
    require(data.size() == rows.count * width, "Wrong dataset size " + name);
    require_finite(data, name);
  });
  const auto type = types<T>();
  const int ndim = width == 1 ? 1 : 2;
  hsize_t dims[2] = {rows.total, width};
  hid_t dataset, space;
  if (writing) {
    space = hid(H5Screate_simple(ndim, dims, nullptr), name);
    dataset = hid(H5Dcreate2(file, name.c_str(), type.file, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name);
  } else {
    const auto actual = shape(name);
    require(actual.size() == static_cast<std::size_t>(ndim) && actual[0] == rows.total &&
                (ndim == 1 || actual[1] == width),
            "Dataset dimensions do not match schema: " + name);
    dataset = hid(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name);
    space = hid(H5Dget_space(dataset), name);
    data.resize(rows.count * width);
  }
  const hsize_t start[2] = {rows.first, 0}, count[2] = {rows.count, width},
                memory_dims[2] = {std::max<hsize_t>(rows.count, 1), width};
  auto memory = hid(H5Screate_simple(ndim, memory_dims, nullptr), name);
  if (rows.count)
    hcheck(H5Sselect_hyperslab(space, H5S_SELECT_SET, start, nullptr, count, nullptr), name);
  else {
    hcheck(H5Sselect_none(space), name);
    hcheck(H5Sselect_none(memory), name);
  }
  T dummy{};
  void *ptr = data.empty() ? static_cast<void *>(&dummy) : static_cast<void *>(data.data());
  // HDF5 1.12 can attempt an undefined file address for a globally empty
  // contiguous dataset. All ranks still create/select/close it collectively;
  // there is no payload transfer when its global extent is zero.
  if (writing && rows.total > 0)
    hcheck(H5Dwrite(dataset, type.memory, memory, space, transfer, ptr), name);
  else if (rows.total > 0)
    hcheck(H5Dread(dataset, type.memory, memory, space, transfer, ptr), name);
  collective_local(comm, [&] {
    if (!writing) require_finite(data, name);
  });
  hcheck(H5Sclose(memory), name);
  hcheck(H5Sclose(space), name);
  hcheck(H5Dclose(dataset), name);
}
template <class T> void StateFile::metadata(const std::string &name, std::vector<T> &data) {
  const hsize_t count = writing ? data.size() : shape(name).at(0);
  if (writing) {
    auto local = rank == 0 ? data : std::vector<T>{};
    array(name, local, {count, 0, rank == 0 ? count : 0});
  } else
    array(name, data, {count, 0, count});
}
void StateFile::string(const std::string &name, std::string &value) {
  std::vector<unsigned char> data(value.begin(), value.end());
  metadata(name, data);
  if (!writing)
    value.assign(data.begin(), data.end());
}
#define TALUS_DATASET_TYPE(T)                                                                     \
  template void StateFile::array(const std::string &, std::vector<T> &, const Rows &, hsize_t);   \
  template void StateFile::metadata(const std::string &, std::vector<T> &);
TALUS_DATASET_TYPE(double)
TALUS_DATASET_TYPE(int)
TALUS_DATASET_TYPE(unsigned char)
TALUS_DATASET_TYPE(std::int64_t)
TALUS_DATASET_TYPE(std::uint64_t)
#undef TALUS_DATASET_TYPE
} // namespace ps
