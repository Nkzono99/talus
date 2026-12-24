#include "talus/state_io.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <hdf5.h>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <type_traits>

namespace ps {
namespace {
[[noreturn]] void io_abort(MPI_Comm comm, const std::string &message) {
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  std::cerr << "talus collective I/O rank " << rank << ": " << message << std::endl;
  MPI_Abort(comm, 1);
  std::abort();
}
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
void hcheck(herr_t result, const std::string &what) {
  require(result >= 0, "HDF5: " + what);
}
hid_t hid(hid_t id, const std::string &what) {
  require(id >= 0, "HDF5: " + what);
  return id;
}
template <class T> hid_t memory_type();
template <class T> hid_t file_type();
template <> hid_t memory_type<double>() {
  return H5T_NATIVE_DOUBLE;
}
template <> hid_t file_type<double>() {
  return H5T_IEEE_F64LE;
}
template <> hid_t memory_type<std::int64_t>() {
  return H5T_NATIVE_INT64;
}
template <> hid_t file_type<std::int64_t>() {
  return H5T_STD_I64LE;
}
template <> hid_t memory_type<std::uint64_t>() {
  return H5T_NATIVE_UINT64;
}
template <> hid_t file_type<std::uint64_t>() {
  return H5T_STD_U64LE;
}
template <> hid_t memory_type<int>() {
  return H5T_NATIVE_INT;
}
template <> hid_t file_type<int>() {
  return H5T_STD_I32LE;
}
template <> hid_t memory_type<unsigned char>() {
  return H5T_NATIVE_UCHAR;
}
template <> hid_t file_type<unsigned char>() {
  return H5T_STD_U8LE;
}
struct File {
  hid_t file = -1, transfer = -1;
  MPI_Comm comm;
  int rank = 0, size = 1;
  bool writing;
  File(const std::string &path, MPI_Comm communicator, bool write)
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
      for (const auto *name :
           {"configuration", "run", "partition", "cells", "nodes", "particles", "surface"}) {
        const auto group = hid(H5Gcreate2(file, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name);
        hcheck(H5Gclose(group), "close group");
      }
  }
  ~File() {
    // H5Fclose is collective. Unwinding into it can deadlock before the outer
    // handler gets to print the original exception and abort the communicator.
    if (std::uncaught_exceptions())
      return;
    if (transfer >= 0)
      H5Pclose(transfer);
    if (file >= 0)
      H5Fclose(file);
  }
  void close() {
    hcheck(H5Pclose(transfer), "close transfer");
    transfer = -1;
    hcheck(H5Fclose(file), "close file");
    file = -1;
  }
  std::vector<hsize_t> shape(const std::string &name) {
    auto d = hid(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name);
    auto s = hid(H5Dget_space(d), name);
    int n = H5Sget_simple_extent_ndims(s);
    require(n > 0 && n <= 2, "Unsupported dataset dimensions: " + name);
    std::vector<hsize_t> dims(n);
    hcheck(H5Sget_simple_extent_dims(s, dims.data(), nullptr), name);
    hcheck(H5Sclose(s), name);
    hcheck(H5Dclose(d), name);
    return dims;
  }
  template <class T>
  void array(const std::string &name, std::vector<T> &data, hsize_t total, hsize_t offset,
             hsize_t rows, hsize_t width = 1) {
    collective_local(comm, [&] {
      require(width > 0 && offset <= total && rows <= total - offset, "Invalid hyperslab " + name);
      if (writing) {
        require(data.size() == rows * width, "Wrong dataset size " + name);
        if constexpr (std::is_same_v<T, double>)
          for (double value : data)
            if (!is_finite(value))
              throw std::runtime_error("Nonfinite checkpoint dataset " + name);
      }
    });
    const int ndim = width == 1 ? 1 : 2;
    hsize_t dims[2] = {total, width};
    hid_t dataset, space;
    if (writing) {
      require(data.size() == rows * width, "Wrong dataset size " + name);
      space = hid(H5Screate_simple(ndim, dims, nullptr), name);
      dataset = hid(H5Dcreate2(file, name.c_str(), file_type<T>(), space, H5P_DEFAULT, H5P_DEFAULT,
                               H5P_DEFAULT),
                    name);
    } else {
      const auto actual = shape(name);
      require(actual.size() == static_cast<std::size_t>(ndim) && actual[0] == total &&
                  (ndim == 1 || actual[1] == width),
              "Dataset dimensions do not match schema: " + name);
      dataset = hid(H5Dopen2(file, name.c_str(), H5P_DEFAULT), name);
      space = hid(H5Dget_space(dataset), name);
      data.resize(rows * width);
    }
    const hsize_t start[2] = {offset, 0}, count[2] = {rows, width},
                  memory_dims[2] = {std::max<hsize_t>(rows, 1), width};
    auto memory = hid(H5Screate_simple(ndim, memory_dims, nullptr), name);
    if (rows)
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
    if (writing && total > 0)
      hcheck(H5Dwrite(dataset, memory_type<T>(), memory, space, transfer, ptr), name);
    else if (total > 0)
      hcheck(H5Dread(dataset, memory_type<T>(), memory, space, transfer, ptr), name);
    collective_local(comm, [&] {
      if constexpr (std::is_same_v<T, double>)
        if (!writing)
          for (double value : data)
            if (!is_finite(value))
              throw std::runtime_error("Nonfinite checkpoint dataset " + name);
    });
    hcheck(H5Sclose(memory), name);
    hcheck(H5Sclose(space), name);
    hcheck(H5Dclose(dataset), name);
  }
  template <class T> void metadata(const std::string &name, std::vector<T> &data) {
    hsize_t count = writing ? data.size() : shape(name).at(0);
    if (writing) {
      auto local = rank == 0 ? data : std::vector<T>{};
      array(name, local, count, 0, rank == 0 ? count : 0);
    } else
      array(name, data, count, 0, count);
  }
  void string(const std::string &name, std::string &value) {
    std::vector<unsigned char> data(value.begin(), value.end());
    metadata(name, data);
    if (!writing)
      value.assign(data.begin(), data.end());
  }
};
std::vector<std::uint64_t> offsets(std::uint64_t count, const Mesh &m) {
  std::vector<std::uint64_t> sizes(m.size), result(m.size + 1);
  MPI_Allgather(&count, 1, MPI_UINT64_T, sizes.data(), 1, MPI_UINT64_T, m.comm);
  for (int r = 0; r < m.size; ++r)
    result[r + 1] = result[r] + sizes[r];
  return result;
}
std::vector<std::uint64_t> partition(File &file, const std::string &name, std::uint64_t total) {
  std::vector<std::uint64_t> saved;
  file.metadata(name, saved);
  require(!saved.empty() && saved.front() == 0 && saved.back() == total &&
              std::is_sorted(saved.begin(), saved.end()),
          "Invalid saved partition");
  if (saved.size() == static_cast<std::size_t>(file.size + 1))
    return saved;
  saved.resize(file.size + 1);
  for (int r = 0; r <= file.size; ++r)
    saved[r] = total * r / file.size;
  return saved;
}
void require_pcg_schema(const std::vector<int> &flags) {
  require(flags.size() == 6 && flags[0] == 2 && flags[1] >= 0,
          "Restart requires PCG64 checkpoint schema v2. SplitMix64 v1 states cannot preserve "
          "their random sequence under PCG64; use the previous binary to continue, or "
          "-mesh_state to reuse only the mesh for a new run.");
}
void random_metadata(File &file) {
  std::string algorithm = random_algorithm;
  file.string("/configuration/random_algorithm", algorithm);
  require(algorithm == random_algorithm,
          "Unsupported checkpoint random algorithm or stream mapping");
}
void run_metadata(File &file, RunState &state) {
  std::vector<int> integer{2,
                           state.step,
                           state.field.neutralizing_background,
                           state.field.free_space,
                           state.field.bem_max_faces,
                           state.field.bem_matrix_free};
  file.metadata("/run/schema_step_flags", integer);
  require_pcg_schema(integer);
  random_metadata(file);
  state.step = integer[1];
  state.field.neutralizing_background = integer[2];
  state.field.free_space = integer[3];
  state.field.bem_max_faces = integer[4];
  state.field.bem_matrix_free = integer[5];
  std::vector<double> real{state.dt,  state.epsilon,        state.bottom,
                           state.top, state.initial_charge, state.step * state.dt};
  file.metadata("/run/parameters", real);
  require(real.size() == 6 && real[0] > 0 && real[1] > 0, "Invalid state parameters");
  for (double x : real)
    require(is_finite(x), "Nonfinite checkpoint parameter");
  state.dt = real[0];
  state.epsilon = real[1];
  state.bottom = real[2];
  state.top = real[3];
  state.initial_charge = real[4];
  require(real[5] == state.step * state.dt, "Checkpoint time mismatch");
  // Absent when every dielectric shares /run/parameters[1], as in older states.
  if (file.writing ? !state.field.material_epsilon.empty()
                   : H5Lexists(file.file, "/run/material_epsilon", H5P_DEFAULT) > 0)
    file.metadata("/run/material_epsilon", state.field.material_epsilon);
  std::vector<std::uint64_t> seed{state.physics.seed};
  file.metadata("/configuration/seed", seed);
  require(seed.size() == 1, "Invalid seed dataset");
  std::string config = file.writing ? state.physics.options() : "";
  file.string("/configuration/physics_options", config);
  if (!file.writing) {
    // Old v2 states used volume-dependent initial weights. Preserve their meaning.
    if (config.find("-init_weight ") == std::string::npos)
      config += "-init_weight volume\n";
    // Legacy checkpoints predate optical shadows. Recompute with the new default.
    if (config.find("-photo_shadowing ") == std::string::npos)
      config += "-photo_shadowing true\n-photo_shadow_samples 65\n";
    PetscOptions options;
    PS_PETSC(PetscOptionsCreate(&options));
    // PETSc's string tokenizer separates on spaces, unlike its options-file reader.
    std::string tokens = config;
    std::replace(tokens.begin(), tokens.end(), '\n', ' ');
    PS_PETSC(PetscOptionsInsertString(options, tokens.c_str()));
    PS_PETSC(PetscOptionsPush(options));
    try {
      state.physics = read_physics(8, 1, 1836, .1, seed[0]);
    } catch (...) {
      PetscOptionsPop();
      PetscOptionsDestroy(&options);
      throw;
    }
    PS_PETSC(PetscOptionsPop());
    PS_PETSC(PetscOptionsDestroy(&options));
    require(state.physics.options() == config, "Physics checkpoint options did not round-trip");
  }
  state.field.floating = state.physics.floating;
  for (const auto &s : state.physics.species)
    for (int tag : s.inflow_tags)
      if (std::find(state.field.reservoir_tags.begin(), state.field.reservoir_tags.end(), tag) == state.field.reservoir_tags.end())
        state.field.reservoir_tags.push_back(tag);
  for (const auto &entry : state.physics.reservoirs)
    if (entry.second.potential) state.field.reservoir_potential[entry.first] = *entry.second.potential;
  if (file.writing || H5Lexists(file.file, "/configuration/surface_options", H5P_DEFAULT) > 0) {
    std::vector<double> settings{state.surface.average_start, state.surface.reset_every,
                                  static_cast<double>(state.surface.filter)};
    file.metadata("/configuration/surface_options", settings);
    require(settings.size() == 3 && (settings[2] == 0 || settings[2] == 1),
            "Invalid surface observable options");
    state.surface = {settings[0], settings[1], settings[2] != 0};
    state.surface.validate();
  }
  if (file.writing || H5Lexists(file.file, "/configuration/ema_options", H5P_DEFAULT) > 0) {
    std::vector<double> settings{state.ema.tau, state.ema.start, static_cast<double>(state.ema.every)};
    file.metadata("/configuration/ema_options", settings);
    require(settings.size() == 3 && settings[2] >= 1 &&
                settings[2] <= std::numeric_limits<int>::max() && std::floor(settings[2]) == settings[2],
            "Invalid EMA checkpoint options");
    state.ema = {settings[0], settings[1], static_cast<int>(settings[2])};
    state.ema.validate();
  }
}
void complete(File &file) {
  std::vector<int> flag{1};
  file.metadata("/run/complete", flag);
  require(flag.size() == 1 && flag[0] == 1, "Incomplete checkpoint");
}
PetscInt index(std::int64_t value) {
  require(value >= std::numeric_limits<PetscInt>::min() &&
              value <= std::numeric_limits<PetscInt>::max(),
          "State index exceeds PETSc integer width");
  return static_cast<PetscInt>(value);
}
template <class T, class Getter>
void write_values(File &f, const std::string &name, hsize_t total, hsize_t start, hsize_t count,
                  hsize_t width, Getter getter) {
  std::vector<T> values;
  values.reserve(count * width);
  for (hsize_t i = 0; i < count; ++i)
    for (hsize_t j = 0; j < width; ++j)
      values.push_back(getter(i, j));
  f.array(name, values, total, start, count, width);
}
template <class T>
std::vector<T> read_values(File &f, const std::string &name, hsize_t total, hsize_t start,
                           hsize_t count, hsize_t width = 1) {
  std::vector<T> result;
  f.array(name, result, total, start, count, width);
  return result;
}
template <class T> void ema_scalar(File &f, const std::string &name, T &value) {
  std::vector<T> data{value};
  f.metadata("/averages/" + name, data);
  require(data.size() == 1, "Invalid EMA metadata: " + name);
  value = data[0];
}
void ema_metadata(File &f, ExponentialAverages &a) {
  int schema = 1, ns = static_cast<int>(a.species_count);
  ema_scalar(f, "schema", schema);
  ema_scalar(f, "species_count", ns);
  require(schema == 1 && ns == static_cast<int>(a.species_count), "Unsupported EMA schema/species");
  ema_scalar(f, "tau", a.options.tau);
  ema_scalar(f, "start", a.options.start);
  ema_scalar(f, "every", a.options.every);
  ema_scalar(f, "W", a.weight);
  ema_scalar(f, "last_update_time", a.last_time);
  ema_scalar(f, "effective_start", a.effective_start);
  ema_scalar(f, "origin_step", a.origin_step);
  ema_scalar(f, "pending_time", a.pending_time);
  a.options.validate();
  require(a.enabled() && a.weight >= 0 && a.weight <= 1 && a.last_time >= 0 &&
              a.effective_start >= a.options.start && a.origin_step >= 0 && a.pending_time >= 0,
          "Invalid EMA checkpoint history");
}
void mesh_metadata(File &f, Mesh &mesh) {
  std::vector<std::int64_t> dimensions{mesh.global_vertices,     mesh.global_nodes,
                                       mesh.global_cells,        mesh.options.periodic[0],
                                       mesh.options.periodic[1], mesh.options.periodic[2]};
  f.metadata("/configuration/mesh", dimensions);
  require(dimensions.size() == 6 && dimensions[0] > 0 && dimensions[1] > 0 &&
              dimensions[2] >= mesh.size,
          "Invalid mesh dimensions or too many restart ranks");
  mesh.global_vertices = index(dimensions[0]);
  mesh.global_nodes = index(dimensions[1]);
  mesh.global_cells = index(dimensions[2]);
  for (int d = 0; d < 3; ++d) {
    require(dimensions[3 + d] == 0 || dimensions[3 + d] == 1, "Invalid periodic flag");
    mesh.options.periodic[d] = dimensions[3 + d];
  }
  std::vector<double> geometry{mesh.lower[0], mesh.lower[1], mesh.lower[2], mesh.upper[0],
                               mesh.upper[1], mesh.upper[2], mesh.hmin};
  f.metadata("/configuration/bounds_hmin", geometry);
  require(geometry.size() == 7 && geometry[6] > 0, "Invalid geometry metadata");
  for (int d = 0; d < 3; ++d) {
    mesh.lower[d] = geometry[d];
    mesh.upper[d] = geometry[d + 3];
    require(mesh.upper[d] > mesh.lower[d], "Invalid mesh extent");
  }
  mesh.hmin = geometry[6];
}
std::string xml(const std::string &s) {
  std::string out;
  for (char c : s) {
    if (c == '&')
      out += "&amp;";
    else if (c == '<')
      out += "&lt;";
    else if (c == '\"')
      out += "&quot;";
    else
      out += c;
  }
  return out;
}
void xdmf(const std::string &path, hsize_t cells, hsize_t faces, hsize_t particles, double time,
          std::size_t ema_species) {
  const auto filename = std::filesystem::path(path).filename().string();
  auto target = std::filesystem::path(path);
  target.replace_extension(".xdmf");
  std::ofstream out(target);
  require(bool(out), "Cannot write XDMF manifest");
  out << std::setprecision(17)
      << "<?xml version=\"1.0\"?>\n<Xdmf Version=\"3.0\"><Domain>\n<Grid Name=\"PIC\" "
         "GridType=\"Collection\" CollectionType=\"Spatial\"><Time Value=\""
      << time << "\"/>\n";
  const auto data = [&](const std::string &dataset, hsize_t rows, int width,
                        const char *type = "Float", int precision = 8) {
    out << "<DataItem Dimensions=\"" << rows;
    if (width > 1)
      out << ' ' << width;
    out << "\" NumberType=\"" << type << "\" Precision=\"" << precision << "\" Format=\"HDF\">"
        << xml(filename) << ':' << dataset << "</DataItem>\n";
  };
  const auto attribute = [&](const char *name, const std::string &dataset, hsize_t rows, int width,
                             const char *center, const char *type = "Float", int precision = 8) {
    out << "<Attribute Name=\"" << name << "\" Center=\"" << center << "\" AttributeType=\""
        << (width == 3 ? "Vector" : "Scalar") << "\">\n";
    data(dataset, rows, width, type, precision);
    out << "</Attribute>\n";
  };
  const auto species_attribute = [&](const std::string &name, const std::string &dataset,
                                      hsize_t rows, int width, std::size_t species) {
    const auto label = name + "_" + std::to_string(species) + "_ema";
    if (ema_species == 1) {
      attribute(label.c_str(), dataset, rows, width, "Cell");
      return;
    }
    out << "<Attribute Name=\"" << label << "\" Center=\"Cell\" AttributeType=\""
        << (width == 3 ? "Vector" : "Scalar") << "\">\n"
        << "<DataItem ItemType=\"HyperSlab\" Dimensions=\"" << rows << ' ' << width << "\">\n"
        << "<DataItem Dimensions=\"3 2\" Format=\"XML\">0 " << width * species
        << " 1 1 " << rows << ' ' << width << "</DataItem>\n";
    data(dataset, rows, width * ema_species);
    out << "</DataItem></Attribute>\n";
  };
  out << "<Grid Name=\"volume\" GridType=\"Uniform\"><Topology TopologyType=\"Tetrahedron\" "
         "NumberOfElements=\""
      << cells << "\">\n";
  data("/cells/connectivity", cells, 4, "Int");
  out << "</Topology><Geometry GeometryType=\"XYZ\">\n";
  data("/cells/points", 4 * cells, 3);
  out << "</Geometry>\n";
  attribute("phi", "/cells/potential", 4 * cells, 1, "Node");
  attribute("E", "/cells/electric", cells, 3, "Cell");
  if (ema_species) {
    attribute("phi_ema", "/averages/cell_potential", 4 * cells, 1, "Node");
    attribute("E_ema", "/averages/electric", cells, 3, "Cell");
    for (std::size_t s = 0; s < ema_species; ++s) {
      species_attribute("density", "/averages/density", cells, 1, s);
      species_attribute("velocity", "/averages/velocity", cells, 3, s);
      species_attribute("temperature", "/averages/temperature", cells, 3, s);
    }
  }
  attribute("material", "/cells/material", cells, 1, "Cell", "Int", 4);
  attribute("global_cell", "/cells/id", cells, 1, "Cell", "Int");
  out << "</Grid>\n";
  if (faces) {
    out << "<Grid Name=\"surface\" GridType=\"Uniform\"><Topology TopologyType=\"Triangle\" "
           "NumberOfElements=\""
        << faces << "\">\n";
    data("/surface/connectivity", faces, 3, "Int");
    out << "</Topology><Geometry GeometryType=\"XYZ\">\n";
    data("/surface/points", 3 * faces, 3);
    out << "</Geometry>\n";
    for (const auto *name : {"charge", "sigma", "normal_electric", "potential", "normal_electric_flux",
                              "normal_electric_filtered", "potential_average", "normal_electric_flux_average", "lit_fraction"})
      attribute(name, std::string("/surface/") + name, faces, 1, "Cell");
    attribute("tag", "/surface/tag", faces, 1, "Cell", "Int", 4);
    if (ema_species) {
      attribute("sigma_ema", "/averages/sigma", faces, 1, "Cell");
      attribute("normal_electric_flux_ema", "/averages/normal_electric_flux", faces, 1, "Cell");
      attribute("potential_ema", "/averages/surface_potential", faces, 1, "Cell");
      for (std::size_t s = 0; s < ema_species; ++s) {
        species_attribute("absorbed_flux", "/averages/absorbed_flux", faces, 1, s);
        species_attribute("emitted_flux", "/averages/emitted_flux", faces, 1, s);
      }
    }
    out << "</Grid>\n";
  }
  if (particles) {
    out << "<Grid Name=\"particles\" GridType=\"Uniform\"><Topology TopologyType=\"Polyvertex\" "
           "NumberOfElements=\""
        << particles << "\"/><Geometry GeometryType=\"XYZ\">\n";
    data("/particles/position", particles, 3);
    out << "</Geometry>\n";
    attribute("velocity", "/particles/velocity", particles, 3, "Node");
    attribute("id", "/particles/id", particles, 1, "Node", "UInt");
    attribute("species", "/particles/species", particles, 1, "Node", "Int", 4);
    attribute("weight", "/particles/weight", particles, 1, "Node");
    out << "</Grid>\n";
  }
  out << "</Grid></Domain></Xdmf>\n";
  out.close();
  require(bool(out), "XDMF write failed");
}
} // namespace
std::string step_file(const std::string &directory, const std::string &prefix, int step) {
  std::ostringstream path;
  path << directory << '/' << prefix << '_' << std::setfill('0') << std::setw(8) << step << ".h5";
  return path.str();
}
RunState read_run_state(const std::string &path, MPI_Comm comm) try {
  require(std::filesystem::path(path).extension() != ".tmp",
          "Incomplete .tmp checkpoint cannot be resumed");
  File file(path, comm, false);
  complete(file);
  RunState state;
  run_metadata(file, state);
  file.close();
  return state;
} catch (const std::exception &e) {
  io_abort(comm, std::string("read_run_state: ") + e.what());
} catch (...) {
  io_abort(comm, "read_run_state: unknown exception");
}
void write_state(const Mesh &m, const Field &field, const ParticleSet &p, const RunState &run,
                 const std::string &path) try {
  collective_local(m.comm, [&] {
    for (const auto &particle : p.particles)
      require(particle.remaining == 0 && particle.end_kick == 0,
              "Checkpoint requires a completed particle step");
    if (m.rank == 0) {
      const auto parent = std::filesystem::path(path).parent_path();
      if (!parent.empty())
        std::filesystem::create_directories(parent);
      require(!std::filesystem::exists(path),
              "Refusing to overwrite an existing HDF5 state: " + path);
    }
  });
  File f(path + ".tmp", m.comm, true);
  RunState state = run;
  state.physics = p.physics;
  state.surface = p.observables.options;
  state.ema = p.averages.options;
  run_metadata(f, state);
  std::vector<double> field_diagnostics{field.neutralizing_charge, field.relative_residual};
  std::vector<std::int64_t> field_iterations{field.iterations};
  f.metadata("/run/field_diagnostics", field_diagnostics);
  f.metadata("/run/field_iterations", field_iterations);
  if(p.physics.weights.mode!="none") {
    std::vector<int> schema{1};
    std::vector<std::uint64_t> counts{p.weight_splits,p.weight_children,p.weight_merges,p.weight_removed};
    MPI_Allreduce(MPI_IN_PLACE,counts.data(),4,MPI_UINT64_T,MPI_SUM,m.comm);
    std::vector<double> changes{global_sum(p.weight_potential_change,m.comm),global_sum(p.weight_kinetic_change,m.comm)};
    f.metadata("/run/weight_schema",schema);
    f.metadata("/run/weight_counts",counts);
    f.metadata("/run/weight_energy_change",changes);
  }
  if (!p.reservoir_feedback.empty()) {
    std::vector<int> schema{1}, keys;
    std::vector<double> values;
    std::vector<std::uint64_t> updates;
    for (const auto &entry : p.reservoir_feedback) {
      keys.push_back(entry.first.first);
      keys.push_back(entry.first.second);
      values.push_back(entry.second.log_scale);
      values.push_back(entry.second.measured_density);
      values.push_back(p.reservoir_layers.at(entry.first.first).volume);
      updates.push_back(entry.second.updates);
    }
    f.metadata("/run/reservoir_schema", schema);
    f.metadata("/run/reservoir_keys", keys);
    f.metadata("/run/reservoir_values", values);
    f.metadata("/run/reservoir_updates", updates);
  }
  if (p.sheath) {
    auto saved = p.sheath->save();
    f.metadata("/run/sheath_counts", saved.counts);
    f.metadata("/run/sheath_values", saved.values);
    f.metadata("/run/sheath_window", saved.sums);
  }
  if (!p.floating_charge.empty()) {
    std::vector<int> tags;
    std::vector<double> charges, potentials;
    for (const auto &body : p.body_charges()) {
      tags.push_back(body.first);
      charges.push_back(body.second);
      potentials.push_back(field.floating_potential.at(body.first));
    }
    f.metadata("/run/floating_tags", tags);
    f.metadata("/run/floating_charge", charges);
    f.metadata("/run/floating_potential", potentials);
  }
  // Only tiny scalar metadata is copied here; cell/field/particle datasets stay distributed.
  Mesh metadata;
  metadata.size = m.size;
  metadata.global_vertices = m.global_vertices;
  metadata.global_nodes = m.global_nodes;
  metadata.global_cells = m.global_cells;
  metadata.options = m.options;
  metadata.lower = m.lower;
  metadata.upper = m.upper;
  metadata.hmin = m.hmin;
  mesh_metadata(f, metadata);
  auto cells = offsets(m.cells.size(), m), nodes = offsets(m.owned_nodes, m),
       particles = offsets(p.particles.size(), m);
  f.metadata("/partition/cells", cells);
  f.metadata("/partition/nodes", nodes);
  f.metadata("/partition/particles", particles);
  for (std::size_t i = 0; i < m.cells.size(); ++i)
    require(m.cells[i].order == static_cast<PetscInt>(cells[m.rank] + i),
            "Checkpoint requires contiguous Morton cells");
  const auto nc = cells.back(), first = cells[m.rank], count = m.cells.size();
  write_values<std::int64_t>(f, "/cells/id", nc, first, count, 1,
                             [&](auto i, auto) { return m.cells[i].id; });
  write_values<std::int64_t>(f, "/cells/vertex", nc, first, count, 4,
                             [&](auto i, auto j) { return m.cells[i].vertex[j]; });
  write_values<std::int64_t>(f, "/cells/field_dof", nc, first, count, 4,
                             [&](auto i, auto j) { return m.cells[i].gid[j]; });
  write_values<std::int64_t>(f, "/cells/neighbor", nc, first, count, 4,
                             [&](auto i, auto j) { return m.cells[i].neighbor_order[j]; });
  write_values<std::int64_t>(f, "/cells/connectivity", nc, first, count, 4,
                             [&](auto i, auto j) { return 4 * (first + i) + j; });
  write_values<int>(f, "/cells/boundary", nc, first, count, 4,
                    [&](auto i, auto j) { return m.cells[i].boundary[j]; });
  write_values<int>(f, "/cells/node_boundary", nc, first, count, 4,
                    [&](auto i, auto j) { return m.cells[i].node_boundary[j]; });
  write_values<int>(f, "/cells/material", nc, first, count, 1,
                    [&](auto i, auto) { return m.cells[i].material; });
  write_values<double>(f, "/cells/shift", nc, first, count, 12,
                       [&](auto i, auto j) { return m.cells[i].neighbor_shift[j / 3][j % 3]; });
  write_values<double>(f, "/cells/points", 4 * nc, 4 * first, 4 * count, 3,
                       [&](auto i, auto j) { return m.cells[i / 4].x[i % 4][j]; });
  write_values<double>(f, "/cells/potential", 4 * nc, 4 * first, 4 * count, 1,
                       [&](auto i, auto) { return field.potential[m.cells[i / 4].node[i % 4]]; });
  write_values<double>(f, "/cells/electric", nc, first, count, 3,
                       [&](auto i, auto j) { return field.electric[i][j]; });
  write_values<double>(f, "/cells/surface_load", nc, first, count, 16,
                       [&](auto i, auto j) { return p.surface[i][j / 4][j % 4]; });
  write_values<double>(f, "/cells/plasma_load", nc, first, count, 4,
                       [&](auto i, auto j) { return field.plasma_load.at(i)[j]; });
  write_values<std::uint64_t>(f, "/cells/birth_counter", nc, first, count, 1,
                              [&](auto i, auto) { return p.birth_counter[i]; });
  const auto nn = nodes.back(), node_first = nodes[m.rank], node_count = m.field_nodes.size();
  write_values<std::int64_t>(f, "/nodes/vertex", nn, node_first, node_count, 1,
                             [&](auto i, auto) { return m.field_nodes[i].vertex; });
  write_values<int>(f, "/nodes/boundary", nn, node_first, node_count, 1,
                    [&](auto i, auto) { return m.field_nodes[i].boundary; });
  write_values<double>(f, "/nodes/position", nn, node_first, node_count, 3,
                       [&](auto i, auto j) { return m.field_nodes[i].x[j]; });
  const double *phi;
  PS_PETSC(VecGetArrayRead(field.phi, &phi));
  write_values<double>(f, "/nodes/potential", nn, node_first, node_count, 1,
                       [&](auto i, auto) { return phi[i]; });
  PS_PETSC(VecRestoreArrayRead(field.phi, &phi));
  const auto np = particles.back(), particle_first = particles[m.rank],
             particle_count = p.particles.size();
  write_values<std::uint64_t>(f, "/particles/id", np, particle_first, particle_count, 1,
                              [&](auto i, auto) { return p.particles[i].id; });
  write_values<std::uint64_t>(f, "/particles/random_state", np, particle_first, particle_count, 2,
                              [&](auto i, auto j) { return p.particles[i].random_state[j]; });
  write_values<std::int64_t>(f, "/particles/cell", np, particle_first, particle_count, 1,
                             [&](auto i, auto) { return m.cells[p.particles[i].cell].order; });
  write_values<int>(f, "/particles/species", np, particle_first, particle_count, 1,
                    [&](auto i, auto) { return p.particles[i].species; });
  write_values<double>(f, "/particles/position", np, particle_first, particle_count, 3,
                       [&](auto i, auto j) { return p.particles[i].x[j]; });
  write_values<double>(f, "/particles/velocity", np, particle_first, particle_count, 3,
                       [&](auto i, auto j) { return p.particles[i].v[j]; });
  write_values<double>(f, "/particles/weight", np, particle_first, particle_count, 1,
                       [&](auto i, auto) { return p.particles[i].weight; });
  write_values<double>(f, "/particles/charge", np, particle_first, particle_count, 1,
                       [&](auto i, auto) { return p.charge(p.particles[i]); });
  write_values<double>(f, "/particles/mass", np, particle_first, particle_count, 1,
                       [&](auto i, auto) { return p.mass(p.particles[i]); });
  std::vector<std::pair<int, int>> faces;
  for (std::size_t i = 0; i < m.cells.size(); ++i)
      for (int j = 0; j < 4; ++j)
        if (observable_face(m.cells[i], j))
          faces.emplace_back(i, j);
  const auto face_offsets = offsets(faces.size(), m);
  const auto nf = face_offsets.back(), face_first = face_offsets[m.rank], face_count = faces.size();
  std::vector<std::uint64_t> cell_face_offset(count);
  std::uint64_t next_face = face_first;
  for (std::size_t ci = 0; ci < count; ++ci) {
    cell_face_offset[ci] = next_face;
    for (int j = 0; j < 4; ++j) if (observable_face(m.cells[ci], j)) ++next_face;
  }
  f.array("/cells/surface_offset", cell_face_offset, nc, first, count);
  const auto values = surface_fields(field, p, p.observables.options.filter);
  write_values<double>(f, "/surface/lit_fraction", nf, face_first, face_count, 1,
      [&](auto i, auto) { auto [ci, face] = faces[i];
        return p.observables.faces.at(surface_key(m.cells[ci], face)).lit_fraction; });
  write_values<double>(
      f, "/surface/points", 3 * nf, 3 * face_first, 3 * face_count, 3, [&](auto i, auto j) {
        const auto [ci, face] = faces[i / 3];
        const int vertex = i % 3 + (i % 3 >= static_cast<std::size_t>(face) ? 1 : 0);
        return m.cells[ci].x[vertex][j];
      });
  write_values<std::int64_t>(f, "/surface/connectivity", nf, face_first, face_count, 3,
                             [&](auto i, auto j) { return 3 * (face_first + i) + j; });
  write_values<int>(f, "/surface/tag", nf, face_first, face_count, 1, [&](auto i, auto) {
    auto [ci, face] = faces[i];
    return m.cells[ci].boundary[face];
  });
  write_values<double>(f, "/surface/charge", nf, face_first, face_count, 1, [&](auto i, auto) {
    auto [ci, face] = faces[i];
    return m.cells[ci].area(face) * face_sigma(m, values, ci, face);
  });
  write_values<double>(f, "/surface/sigma", nf, face_first, face_count, 1, [&](auto i, auto) {
    auto [ci, face] = faces[i];
    return face_sigma(m, values, ci, face);
  });
  write_values<double>(f, "/surface/normal_electric", nf, face_first, face_count, 1,
                       [&](auto i, auto) {
                         auto [ci, face] = faces[i];
                         return -dot(field.electric[ci], m.cells[ci].outward(face));
                       });
  write_values<std::uint64_t>(f, "/surface/id", nf, face_first, face_count, 1,
      [&](auto i, auto) { auto [ci, face] = faces[i]; return surface_key(m.cells[ci], face); });
  write_values<std::int64_t>(f, "/surface/cell_id", nf, face_first, face_count, 1,
      [&](auto i, auto) { return m.cells[faces[i].first].id; });
  write_values<double>(f, "/surface/area", nf, face_first, face_count, 1,
      [&](auto i, auto) { auto [ci, face] = faces[i]; return m.cells[ci].area(face); });
  const char *names[] = {"potential", "normal_electric_raw", "normal_electric_flux", "normal_electric_filtered"};
  for (int k = 0; k < 4; ++k) {
    write_values<double>(f, std::string("/surface/") + names[k], nf, face_first, face_count, 1,
        [&](auto i, auto) { auto [ci, face] = faces[i]; return face_fields(field, values, ci, face)[k]; });
    write_values<double>(f, std::string("/surface/") + names[k] + "_integral", nf, face_first, face_count, 1,
        [&](auto i, auto) { auto [ci, face] = faces[i];
          return p.observables.faces.at(surface_key(m.cells[ci], face)).integral[k]; });
    write_values<double>(f, std::string("/surface/") + names[k] + "_average", nf, face_first, face_count, 1,
        [&](auto i, auto) { auto [ci, face] = faces[i];
          return p.observables.duration > 0 ?
            p.observables.faces.at(surface_key(m.cells[ci], face)).integral[k] / p.observables.duration : 0.; });
  }
  write_values<std::int64_t>(f, "/surface/node_dof", 3 * nf, 3 * face_first, 3 * face_count, 1,
      [&](auto i, auto) { auto [ci, face] = faces[i / 3];
        return m.cells[ci].gid[i % 3 + (i % 3 >= static_cast<std::size_t>(face))]; });
  const char *node_names[] = {"node_area", "node_normal_electric_flux", "node_normal_electric_filtered", "node_sigma"};
  const std::vector<double> *node_values[] = {&values.area, &values.flux, &values.filtered, &values.sigma};
  for (int k = 0; k < 4; ++k)
    write_values<double>(f, std::string("/surface/") + node_names[k], 3 * nf, 3 * face_first, 3 * face_count, 1,
        [&](auto i, auto) { auto [ci, face] = faces[i / 3];
          const auto node = m.cells[ci].node[i % 3 + (i % 3 >= static_cast<std::size_t>(face))];
          if (field.options.floating.count(m.cells[ci].boundary[face])) {
            if (k == 0) return values.body_area[node];
            if (k == 3) return values.body_sigma[node];
          }
          return (*node_values[k])[node]; });
  const auto ns = p.physics.species.size();
  const auto ledger_at = [&](std::size_t i, std::size_t si) -> const SpeciesLedger & {
    auto [ci, face] = faces[i];
    return p.observables.faces.at(surface_key(m.cells[ci], face)).species.at(si);
  };
  for (bool step : {false, true}) {
    const auto prefix = std::string("/surface/") + (step ? "step_" : "total_");
    write_values<std::uint64_t>(f, prefix + "count", nf, face_first, face_count, ns * surface_event_count,
        [&](auto i, auto j) { const auto &s = ledger_at(i, j / surface_event_count);
          return (step ? s.step_count : s.count)[j % surface_event_count]; });
    write_values<double>(f, prefix + "charge", nf, face_first, face_count, ns * surface_event_count,
        [&](auto i, auto j) { const auto &s = ledger_at(i, j / surface_event_count);
          return (step ? s.step_charge : s.charge)[j % surface_event_count]; });
  }
  for (bool emitted : {false, true}) {
    const std::string prefix = std::string("/surface/") + (emitted ? "emitted" : "absorbed");
    write_values<double>(f, prefix + "_charge", nf, face_first, face_count, ns,
        [&](auto i, auto j) { const auto &s = ledger_at(i, j); return emitted ? s.emitted : s.absorbed; });
    write_values<double>(f, prefix + "_current_average", nf, face_first, face_count, ns,
        [&](auto i, auto j) { const auto &s = ledger_at(i, j);
          return p.observables.options.average_start >= 0 && p.observables.duration > 0 ?
              (emitted ? s.emitted : s.absorbed) / p.observables.duration : 0.; });
  }
  std::vector<int> average_valid{p.observables.options.average_start >= 0 && p.observables.duration > 0};
  f.metadata("/surface/average_valid", average_valid);
  std::vector<double> window{p.observables.window_start, p.observables.duration, p.observables.last_time};
  f.metadata("/surface/window", window);
  std::vector<int> schema{1, static_cast<int>(ns), surface_event_count, p.observables.history_complete};
  f.metadata("/surface/schema", schema);
  if (p.averages.enabled()) {
    const auto group = hid(H5Gcreate2(f.file, "/averages", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), "averages");
    hcheck(H5Gclose(group), "close averages");
    const auto &a = p.averages;
    // Only scalar state is copied; arrays remain rank-local hyperslabs.
    ExponentialAverages metadata;
    metadata.options = a.options; metadata.species_count = ns;
    metadata.weight = a.weight; metadata.last_time = a.last_time;
    metadata.effective_start = a.effective_start; metadata.origin_step = a.origin_step;
    metadata.pending_time = a.pending_time;
    ema_metadata(f, metadata);
    write_values<double>(f, "/averages/potential_sum", nn, node_first, node_count, 1,
        [&](auto i, auto) { return a.potential.at(i); });
    write_values<double>(f, "/averages/potential", nn, node_first, node_count, 1,
        [&](auto i, auto) { return a.corrected(a.potential.at(i)); });
    const auto local_phi = a.local_potential(field);
    write_values<double>(f, "/averages/cell_potential", 4 * nc, 4 * first, 4 * count, 1,
        [&](auto i, auto) { return local_phi[m.cells[i / 4].node[i % 4]]; });
    write_values<double>(f, "/averages/cell_sums", nc, first, count, a.cell_width(),
        [&](auto i, auto j) { return a.cells.at(i * a.cell_width() + j); });
    write_values<double>(f, "/averages/electric", nc, first, count, 3,
        [&](auto i, auto j) { return a.corrected(a.cells[i * a.cell_width() + j]); });
    write_values<double>(f, "/averages/density", nc, first, count, ns,
        [&](auto i, auto s) { return a.corrected(a.cells[i * a.cell_width() + 3 + 7 * s]); });
    for (bool temperature : {false, true})
      write_values<double>(f, temperature ? "/averages/temperature" : "/averages/velocity", nc, first, count, 3 * ns,
          [&](auto i, auto j) {
            const auto *moments = a.cells.data() + i * a.cell_width() + 3 + 7 * (j / 3);
            return temperature ? ExponentialAverages::temperature(moments, j % 3, p.physics.species[j / 3].mass)
                               : ExponentialAverages::velocity(moments, j % 3);
          });
    const auto face_row = [&](std::size_t i) -> const std::vector<double> & {
      auto [ci, face] = faces[i];
      return a.faces.at(surface_key(m.cells[ci], face));
    };
    write_values<double>(f, "/averages/face_sums", nf, face_first, face_count, a.face_width(),
        [&](auto i, auto j) { return face_row(i)[j]; });
    for (int k = 0; k < 2; ++k)
      write_values<double>(f, k ? "/averages/normal_electric_flux" : "/averages/sigma", nf, face_first, face_count, 1,
          [&](auto i, auto) { return a.corrected(face_row(i)[k]); });
    for (int k = 0; k < 2; ++k)
      write_values<double>(f, k ? "/averages/emitted_flux" : "/averages/absorbed_flux", nf, face_first, face_count, ns,
          [&](auto i, auto s) { return a.corrected(face_row(i)[2 + k * ns + s]); });
    write_values<double>(f, "/averages/surface_potential", nf, face_first, face_count, 1,
        [&](auto i, auto) {
          auto [ci, face] = faces[i]; double sum = 0;
          for (int j = 0; j < 4; ++j) if (j != face) sum += local_phi[m.cells[ci].node[j]] / 3;
          return sum;
        });
  }
  std::vector<double> ledger{p.electrode_charge, p.absorbed_energy, p.external_charge,
                             p.external_energy,  p.emitted_energy,  p.reflection_heat};
  MPI_Allreduce(MPI_IN_PLACE, ledger.data(), ledger.size(), MPI_DOUBLE, MPI_SUM, m.comm);
  f.metadata("/run/ledger", ledger);
  std::vector<std::uint64_t> events{p.dielectric_hits, p.electrode_hits, p.migrations, p.injected,
                                    p.emitted,         p.escaped,        p.reflected};
  MPI_Allreduce(MPI_IN_PLACE, events.data(), events.size(), MPI_UINT64_T, MPI_SUM, m.comm);
  f.metadata("/run/events", events);
  std::vector<double> trapped_ledger{global_sum(p.sliding_heat, m.comm)};
  std::vector<std::uint64_t> trapped_events{p.surface_hops, p.surface_slides};
  MPI_Allreduce(MPI_IN_PLACE, trapped_events.data(), 2, MPI_UINT64_T, MPI_SUM, m.comm);
  f.metadata("/run/trapped_ledger", trapped_ledger);
  f.metadata("/run/trapped_events", trapped_events);
  complete(f);
  f.close();
  MPI_Barrier(m.comm);
  if (m.rank == 0) {
    std::filesystem::rename(path + ".tmp", path);
    xdmf(path, nc, nf, np, state.step * state.dt, p.averages.enabled() ? ns : 0);
  }
  MPI_Barrier(m.comm);
} catch (const std::exception &e) {
  io_abort(m.comm, std::string("write_state: ") + e.what());
} catch (...) {
  io_abort(m.comm, "write_state: unknown exception");
}
Mesh read_mesh_state(const std::string &path, MPI_Comm comm) try {
  File file(path, comm, false);
  complete(file);
  Mesh mesh;
  mesh.comm = comm;
  MPI_Comm_rank(comm, &mesh.rank);
  MPI_Comm_size(comm, &mesh.size);
  mesh_metadata(file, mesh);
  const auto cells = partition(file, "/partition/cells", mesh.global_cells),
             nodes = partition(file, "/partition/nodes", mesh.global_nodes);
  mesh.cell_offsets.assign(cells.begin(), cells.end());
  mesh.resized_partition = file.shape("/partition/cells").at(0) != static_cast<std::uint64_t>(mesh.size + 1);
  const auto first = cells[mesh.rank], count = cells[mesh.rank + 1] - first, total = cells.back();
  mesh.cells.resize(count);
  auto id = read_values<std::int64_t>(file, "/cells/id", total, first, count);
  auto vertex = read_values<std::int64_t>(file, "/cells/vertex", total, first, count, 4);
  auto dof = read_values<std::int64_t>(file, "/cells/field_dof", total, first, count, 4);
  auto neighbor = read_values<std::int64_t>(file, "/cells/neighbor", total, first, count, 4);
  auto boundary = read_values<int>(file, "/cells/boundary", total, first, count, 4);
  auto node_bc = read_values<int>(file, "/cells/node_boundary", total, first, count, 4);
  auto material = read_values<int>(file, "/cells/material", total, first, count);
  auto shift = read_values<double>(file, "/cells/shift", total, first, count, 12);
  auto points = read_values<double>(file, "/cells/points", 4 * total, 4 * first, 4 * count, 3);
  for (std::size_t i = 0; i < count; ++i) {
    auto &c = mesh.cells[i];
    c.order = index(first + i);
    c.id = index(id[i]);
    c.material = material[i];
    require(c.id >= 0 && c.id < mesh.global_cells && valid_material(c.material),
            "Invalid checkpoint cell");
    for (int j = 0; j < 4; ++j) {
      c.vertex[j] = index(vertex[4 * i + j]);
      c.gid[j] = index(dof[4 * i + j]);
      c.boundary[j] = boundary[4 * i + j];
      c.node_boundary[j] = node_bc[4 * i + j];
      require(c.vertex[j] >= 0 && c.vertex[j] < mesh.global_vertices && c.gid[j] >= 0 &&
                  c.gid[j] < mesh.global_nodes,
              "Invalid checkpoint node");
      c.neighbor_order[j] = index(neighbor[4 * i + j]);
      require(c.neighbor_order[j] >= -1 && c.neighbor_order[j] < mesh.global_cells,
              "Invalid checkpoint neighbor");
      if (c.neighbor_order[j] < 0) {
        c.neighbor_rank[j] = -1;
        c.neighbor_cell[j] = -1;
      } else {
        const int owner =
            std::upper_bound(cells.begin(), cells.end(), c.neighbor_order[j]) - cells.begin() - 1;
        c.neighbor_rank[j] = owner;
        c.neighbor_cell[j] = mpi_count(c.neighbor_order[j] - cells[owner]);
      }
      for (int d = 0; d < 3; ++d) {
        c.x[j][d] = points[12 * i + 3 * j + d];
        c.neighbor_shift[j][d] = shift[12 * i + 3 * j + d];
        require(is_finite(c.x[j][d]) && is_finite(c.neighbor_shift[j][d]),
                "Nonfinite checkpoint geometry");
      }
    }
    c.geometry();
  }
  const auto node_first = nodes[mesh.rank], node_count = nodes[mesh.rank + 1] - node_first;
  mesh.owned_nodes = index(node_count);
  mesh.field_nodes.resize(node_count);
  auto node_vertex =
      read_values<std::int64_t>(file, "/nodes/vertex", mesh.global_nodes, node_first, node_count);
  auto node_boundary =
      read_values<int>(file, "/nodes/boundary", mesh.global_nodes, node_first, node_count);
  auto position =
      read_values<double>(file, "/nodes/position", mesh.global_nodes, node_first, node_count, 3);
  for (std::size_t i = 0; i < node_count; ++i)
    mesh.field_nodes[i] = {index(node_first + i),
                           {position[3 * i], position[3 * i + 1], position[3 * i + 2]},
                           node_boundary[i],
                           index(node_vertex[i])};
  mesh.refresh_local_nodes();
  file.close();
  return mesh;
} catch (const std::exception &e) {
  io_abort(comm, std::string("read_mesh_state: ") + e.what());
} catch (...) {
  io_abort(comm, "read_mesh_state: unknown exception");
}
void restore_state(const std::string &path, ParticleSet &p, Field &field) try {
  const auto &m = p.mesh;
  require(p.particles.empty(), "Restart requires an empty particle set");
  File f(path, m.comm, false);
  complete(f);
  std::vector<int> flags;
  f.metadata("/run/schema_step_flags", flags);
  require_pcg_schema(flags);
  random_metadata(f);
  const bool has_weights=H5Lexists(f.file,"/run/weight_schema",H5P_DEFAULT)>0;
  if (H5Lexists(f.file, "/run/field_diagnostics", H5P_DEFAULT) > 0) {
    std::vector<double> values;
    std::vector<std::int64_t> iterations;
    f.metadata("/run/field_diagnostics", values);
    f.metadata("/run/field_iterations", iterations);
    require(values.size() == 2 && values[1] >= 0 && iterations.size() == 1 && iterations[0] >= 0,
            "Invalid saved field diagnostics");
    field.neutralizing_charge = values[0];
    field.relative_residual = values[1];
    field.iterations = index(iterations[0]);
  }
  require(has_weights==(p.physics.weights.mode!="none"),"Missing/unexpected weight-control checkpoint state");
  if(has_weights) {
    std::vector<int> schema;
    std::vector<std::uint64_t> counts;
    std::vector<double> changes;
    f.metadata("/run/weight_schema",schema);
    f.metadata("/run/weight_counts",counts);
    f.metadata("/run/weight_energy_change",changes);
    require(schema==std::vector<int>{1} && counts.size()==4 && changes.size()==2,
            "Invalid weight-control checkpoint schema/dimensions");
    if(m.rank==0) {
      p.weight_splits=counts[0]; p.weight_children=counts[1]; p.weight_merges=counts[2]; p.weight_removed=counts[3];
      p.weight_potential_change=changes[0]; p.weight_kinetic_change=changes[1];
    }
  }
  const bool has_reservoir = H5Lexists(f.file, "/run/reservoir_schema", H5P_DEFAULT) > 0;
  require(has_reservoir == !p.reservoir_feedback.empty(), "Missing/unexpected reservoir feedback checkpoint state");
  if (has_reservoir) {
    std::vector<int> schema, keys;
    std::vector<double> values;
    std::vector<std::uint64_t> updates;
    f.metadata("/run/reservoir_schema", schema);
    f.metadata("/run/reservoir_keys", keys);
    f.metadata("/run/reservoir_values", values);
    f.metadata("/run/reservoir_updates", updates);
    const auto count = p.reservoir_feedback.size();
    require(schema == std::vector<int>{1} && keys.size() == 2 * count &&
                values.size() == 3 * count && updates.size() == count,
            "Invalid reservoir feedback checkpoint dimensions/schema");
    std::size_t i = 0;
    for (auto &entry : p.reservoir_feedback) {
      require(keys[2*i] == entry.first.first && keys[2*i+1] == entry.first.second,
              "Reservoir feedback checkpoint tag/species mismatch");
      auto &layer = p.reservoir_layers.at(entry.first.first);
      const double limit = std::log(p.physics.reservoirs.at(entry.first.first).max_scale);
      require(std::abs(values[3*i]) <= limit && is_finite(values[3*i+1]) &&
                  values[3*i+1] >= 0 && values[3*i+2] > 0 &&
                  std::abs(values[3*i+2] - layer.volume) <= 1e-12 * layer.volume &&
                  updates[i] == static_cast<std::uint64_t>(flags.at(1)),
              "Invalid reservoir feedback checkpoint state");
      entry.second = {values[3*i], values[3*i+1], updates[i]};
      layer.volume = values[3*i+2]; // Retain the saved normalization across rank changes.
      ++i;
    }
  }
  const bool has_sheath = H5Lexists(f.file, "/run/sheath_counts", H5P_DEFAULT) > 0;
  require(has_sheath == bool(p.sheath), "Missing/unexpected outer sheath checkpoint state");
  if (has_sheath) {
    OuterSheath::Saved saved;
    f.metadata("/run/sheath_counts", saved.counts);
    f.metadata("/run/sheath_values", saved.values);
    f.metadata("/run/sheath_window", saved.sums);
    p.sheath->restore(saved);
  }
  const auto total = m.global_cells, first = m.cell_offsets[m.rank];
  const auto count = m.cells.size();
  auto surface = read_values<double>(f, "/cells/surface_load", total, first, count, 16);
  if (H5Lexists(f.file, "/cells/plasma_load", H5P_DEFAULT) > 0) {
    const auto load = read_values<double>(f, "/cells/plasma_load", total, first, count, 4);
    for (std::size_t ci = 0; ci < count; ++ci)
      std::copy_n(load.begin() + 4 * ci, 4, field.plasma_load[ci].begin());
  }
  p.birth_counter = read_values<std::uint64_t>(f, "/cells/birth_counter", total, first, count);
  for (std::size_t i = 0; i < count; ++i) {
    require(p.birth_counter[i] <= (std::uint64_t{1} << 32), "Invalid checkpoint birth counter");
    for (int face = 0; face < 4; ++face)
      for (int node = 0; node < 4; ++node) {
        const double value = surface[16 * i + 4 * face + node];
        require(is_finite(value), "Nonfinite surface charge");
        p.surface[i][face][node] = value;
      }
  }
  if (H5Lexists(f.file, "/surface/schema", H5P_DEFAULT) > 0) {
    const auto ns = p.physics.species.size();
    std::vector<int> schema;
    f.metadata("/surface/schema", schema);
    require(schema.size() == 4 && schema[0] == 1 && schema[1] == static_cast<int>(ns) &&
                schema[2] == surface_event_count && (schema[3] == 0 || schema[3] == 1),
            "Unsupported surface ledger schema");
    p.observables.history_complete = schema[3];
    std::vector<double> settings, window;
    f.metadata("/configuration/surface_options", settings);
    require(settings.size() == 3 && (settings[2] == 0 || settings[2] == 1), "Invalid surface options");
    p.observables.options = {settings[0], settings[1], settings[2] != 0};
    p.observables.options.validate();
    f.metadata("/surface/window", window);
    require(window.size() == 3 && window[0] >= 0 && window[1] >= 0 && window[2] >= 0,
            "Invalid surface averaging window");
    p.observables.window_start = window[0];
    p.observables.duration = window[1];
    p.observables.last_time = window[2];
    const auto nf = f.shape("/surface/id").at(0);
    auto starts = read_values<std::uint64_t>(f, "/cells/surface_offset", total, first, count);
    const auto offset = starts.empty() ? nf : starts.front();
    const auto number = p.observables.faces.size();
    const auto keys = read_values<std::uint64_t>(f, "/surface/id", nf, offset, number);
    std::vector<FaceObservable *> rows;
    std::size_t row = 0;
    for (auto &entry : p.observables.faces) {
      require(entry.first == keys.at(row++), "Surface checkpoint topology mismatch");
      rows.push_back(&entry.second);
    }
    for (bool step : {false, true}) {
      const auto prefix = std::string("/surface/") + (step ? "step_" : "total_");
      const auto counts = read_values<std::uint64_t>(f, prefix + "count", nf, offset, number, ns * surface_event_count);
      const auto charges = read_values<double>(f, prefix + "charge", nf, offset, number, ns * surface_event_count);
      for (std::size_t i = 0; i < number; ++i)
        for (std::size_t si = 0; si < ns; ++si)
          for (int k = 0; k < surface_event_count; ++k) {
            auto &s = rows[i]->species[si];
            const auto j = (i * ns + si) * surface_event_count + k;
            (step ? s.step_count : s.count)[k] = counts[j];
            (step ? s.step_charge : s.charge)[k] = charges[j];
          }
    }
    const auto absorbed = read_values<double>(f, "/surface/absorbed_charge", nf, offset, number, ns);
    const auto emitted = read_values<double>(f, "/surface/emitted_charge", nf, offset, number, ns);
    for (std::size_t i = 0; i < number; ++i)
      for (std::size_t si = 0; si < ns; ++si) {
        rows[i]->species[si].absorbed = absorbed[i * ns + si];
        rows[i]->species[si].emitted = emitted[i * ns + si];
      }
    const char *names[] = {"potential", "normal_electric_raw", "normal_electric_flux", "normal_electric_filtered"};
    for (int k = 0; k < 4; ++k) {
      const auto integrals = read_values<double>(f, std::string("/surface/") + names[k] + "_integral",
                                                 nf, offset, number);
      for (std::size_t i = 0; i < number; ++i) rows[i]->integral[k] = integrals[i];
    }
  } else {
    std::vector<double> parameters;
    f.metadata("/run/parameters", parameters);
    require(parameters.size() == 6, "Invalid legacy run parameters");
    p.observables.window_start = p.observables.last_time = parameters[5];
    p.observables.history_complete = false;
  }
  PetscInt node_first, node_last;
  PS_PETSC(VecGetOwnershipRange(field.phi, &node_first, &node_last));
  if (H5Lexists(f.file, "/averages", H5P_DEFAULT) > 0) {
    auto &a = p.averages;
    a.species_count = p.physics.species.size();
    ema_metadata(f, a);
    a.potential = read_values<double>(f, "/averages/potential_sum", m.global_nodes, node_first, node_last - node_first);
    a.cells = read_values<double>(f, "/averages/cell_sums", total, first, count, a.cell_width());
    const auto nf = f.shape("/surface/id").at(0);
    const auto starts = read_values<std::uint64_t>(f, "/cells/surface_offset", total, first, count);
    const auto offset = starts.empty() ? nf : starts.front();
    const auto number = p.observables.faces.size();
    const auto rows = read_values<double>(f, "/averages/face_sums", nf, offset, number, a.face_width());
    std::size_t row = 0;
    for (const auto &face : p.observables.faces) {
      a.faces[face.first].assign(rows.begin() + row * a.face_width(), rows.begin() + (row + 1) * a.face_width());
      ++row;
    }
  }
  auto potential = read_values<double>(f, "/nodes/potential", m.global_nodes, node_first,
                                       node_last - node_first);
  double *phi;
  PS_PETSC(VecGetArray(field.phi, &phi));
  std::copy(potential.begin(), potential.end(), phi);
  PS_PETSC(VecRestoreArray(field.phi, &phi));
  field.restore_potential();
  if (!p.floating_charge.empty()) {
    std::vector<int> tags;
    std::vector<double> charges, potentials;
    f.metadata("/run/floating_tags", tags);
    f.metadata("/run/floating_charge", charges);
    f.metadata("/run/floating_potential", potentials);
    require(tags.size() == p.floating_charge.size() && charges.size() == tags.size() &&
                potentials.size() == tags.size(), "Invalid floating checkpoint datasets");
    field.gather();
    std::size_t j = 0;
    for (auto &body : p.floating_charge) {
      require(tags[j] == body.first && is_finite(charges[j]) && is_finite(potentials[j]),
              "Invalid floating checkpoint tag/charge/potential");
      require(std::abs(field.floating_potential.at(body.first) - potentials[j]) <
                  1e-11 * std::max(1., std::abs(potentials[j])), "Floating checkpoint potential mismatch");
      body.second = m.rank == 0 ? charges[j] : 0.;
      field.floating_charge[body.first] = charges[j++];
    }
  }
  const auto np = f.shape("/particles/id").at(0);
  const auto part = partition(f, "/partition/particles", np);
  const auto start = part[m.rank], n = part[m.rank + 1] - start;
  auto ids = read_values<std::uint64_t>(f, "/particles/id", np, start, n);
  auto rng = read_values<std::uint64_t>(f, "/particles/random_state", np, start, n, 2);
  auto cells = read_values<std::int64_t>(f, "/particles/cell", np, start, n);
  auto species = read_values<int>(f, "/particles/species", np, start, n);
  auto x = read_values<double>(f, "/particles/position", np, start, n, 3),
       v = read_values<double>(f, "/particles/velocity", np, start, n, 3),
       weight = read_values<double>(f, "/particles/weight", np, start, n),
       charge = read_values<double>(f, "/particles/charge", np, start, n),
       mass = read_values<double>(f, "/particles/mass", np, start, n);
  std::vector<std::size_t> destination_counts(m.size);
  for (auto cell : cells) {
    require(cell >= 0 && cell < m.global_cells, "Invalid checkpoint particle owner/species");
    const auto owner = std::upper_bound(m.cell_offsets.begin(), m.cell_offsets.end(), cell) -
                       m.cell_offsets.begin() - 1;
    ++destination_counts[owner];
  }
  std::vector<std::vector<Particle>> outgoing(m.size);
  for (int r = 0; r < m.size; ++r) outgoing[r].reserve(destination_counts[r]);
  for (std::size_t i = 0; i < n; ++i) {
    require(cells[i] >= 0 && cells[i] < m.global_cells && species[i] >= 0 &&
                species[i] < static_cast<int>(p.physics.species.size()),
            "Invalid checkpoint particle owner/species");
    const int owner = std::upper_bound(m.cell_offsets.begin(), m.cell_offsets.end(), cells[i]) -
                      m.cell_offsets.begin() - 1;
    Particle particle;
    particle.id = ids[i];
    particle.random_state = {rng[2 * i], rng[2 * i + 1]};
    particle.cell = mpi_count(cells[i] - m.cell_offsets[owner]);
    particle.species = species[i];
    particle.weight = weight[i];
    const auto &model = p.physics.species[particle.species];
    require(particle.weight > 0 && is_finite(particle.weight) &&
                charge[i] == model.charge && mass[i] == model.mass,
            "Invalid checkpoint particle properties");
    for (int d = 0; d < 3; ++d) {
      particle.x[d] = x[3 * i + d];
      particle.v[d] = v[3 * i + d];
      require(is_finite(particle.x[d]) && is_finite(particle.v[d]),
              "Nonfinite checkpoint particle");
    }
    outgoing[owner].push_back(particle);
  }
  // Release the decoded columns before allocating communication/receive buffers.
  decltype(ids)().swap(ids); decltype(rng)().swap(rng);
  decltype(cells)().swap(cells); decltype(species)().swap(species);
  decltype(x)().swap(x); decltype(v)().swap(v); decltype(weight)().swap(weight);
  decltype(charge)().swap(charge); decltype(mass)().swap(mass);
  p.particles = exchange_records(std::move(outgoing), m.comm);
  for (const auto &particle : p.particles) {
    const auto &c = m.cells.at(particle.cell);
    const auto w = c.barycentric(particle.x);
    require(c.material == 1 && *std::min_element(w.begin(), w.end()) >= -c.barycentric_tolerance(particle.x, 1e-8),
            "Checkpoint particle is outside its cell");
  }
  std::vector<double> ledger;
  f.metadata("/run/ledger", ledger);
  std::vector<std::uint64_t> events;
  f.metadata("/run/events", events);
  require(ledger.size() == 6 && events.size() == 7, "Invalid checkpoint ledger");
  if (m.rank != 0) {
    std::fill(ledger.begin(), ledger.end(), 0);
    std::fill(events.begin(), events.end(), 0);
  }
  p.electrode_charge = ledger[0];
  p.absorbed_energy = ledger[1];
  p.external_charge = ledger[2];
  p.external_energy = ledger[3];
  p.emitted_energy = ledger[4];
  p.reflection_heat = ledger[5];
  p.dielectric_hits = events[0];
  p.electrode_hits = events[1];
  p.migrations = events[2];
  p.injected = events[3];
  p.emitted = events[4];
  p.escaped = events[5];
  p.reflected = events[6];
  const htri_t has_trapped = H5Lexists(f.file, "/run/trapped_ledger", H5P_DEFAULT);
  hcheck(has_trapped, "trapped ledger presence");
  if (has_trapped) {
    std::vector<double> heat;
    std::vector<std::uint64_t> counts;
    f.metadata("/run/trapped_ledger", heat);
    f.metadata("/run/trapped_events", counts);
    require(heat.size() == 1 && counts.size() == 2, "Invalid trapped-particle ledger");
    p.sliding_heat = m.rank == 0 ? heat[0] : 0;
    p.surface_hops = m.rank == 0 ? counts[0] : 0;
    p.surface_slides = m.rank == 0 ? counts[1] : 0;
  }
  f.close();
  field.gather();
} catch (const std::exception &e) {
  io_abort(p.mesh.comm, std::string("restore_state: ") + e.what());
} catch (...) {
  io_abort(p.mesh.comm, "restore_state: unknown exception");
}
} // namespace ps
