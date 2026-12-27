#include "talus/data_export.hpp"
#include "talus/case.hpp"
#include "talus/parallel.hpp"
#include "talus/particles.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <type_traits>
#ifdef TALUS_WITH_COTOCOA
#include <cotocoa.h>
#endif

namespace ps {
#ifdef TALUS_WITH_COTOCOA
namespace {
constexpr const char *program = "talus", *time_unit = "1/omega_pe";
// The columns of the tables. Where /nodes, /cells, /surface and /particles of the HDF5 state have a dataset of
// the same name, the values are the same; surface_fields sums over the ranks, and repeats itself to round-off.
using Names = std::vector<const char *>;
const Names mesh_columns{"id", "boundary", "x", "y", "z"};
const Names node_columns{"id", "boundary", "x", "y", "z", "potential"};
const Names cell_columns{
    "id", "material", "x", "y", "z", "volume", "x1", "y1", "z1", "x2", "y2", "z2", "x3", "y3", "z3", "x4", "y4", "z4",
    "node1", "node2", "node3", "node4", "potential1", "potential2", "potential3", "potential4", "ex", "ey", "ez",
    "charge_density"};
const Names surface_columns{
    "id", "tag", "x", "y", "z", "area", "x1", "y1", "z1", "x2", "y2", "z2", "x3", "y3", "z3", "node1", "node2", "node3",
    "sigma", "charge", "potential", "normal_electric_raw", "normal_electric_flux", "lit_fraction"};
const Names particle_columns{"id", "species", "x", "y", "z", "vx", "vy", "vz", "weight"};
const std::pair<const char *, const Names &> tables[] = {
    {"mesh", mesh_columns}, {"nodes", node_columns}, {"cells", cell_columns}, {"surface", surface_columns},
    {"particles", particle_columns}};
// The fields that another program can give.
struct Input {
  const char *name, *axis, *units; // without an axis: a vector
};
const Input inputs[] = {{"e0", "", "T0/(e L0)"}, {"b0", "", "me/(e t0)"}, {"potential", "node", "T0/e"}};

void check(int status, const cotocoa_error &error) {
  if (status == COTOCOA_OK) return;
  const std::string message = error.message;
  throw std::runtime_error(message.rfind("[export]", 0) == 0 ? message : "[export] " + message);
}
struct Settings {
  cotocoa_export *handle = nullptr;
  explicit Settings(const std::string &json) {
    std::string provides = "grid potential node\n";
    for (const auto &[name, columns] : tables) {
      provides += std::string("rows ") + name;
      for (const auto *column : columns) provides += std::string(" ") + column;
      provides += '\n';
    }
    for (const auto &input : inputs) // the axis of a vector has the name that CoToCoA gives one without a name
      provides += std::string("input ") + input.name + ' ' + (*input.axis ? input.axis : "axis_0") + '\n';
    cotocoa_error error{};
    check(cotocoa_export_read(program, json.c_str(), provides.c_str(), &handle, &error), error);
  }
  ~Settings() { cotocoa_export_release(handle); }
  Settings(const Settings &) = delete;
  Settings &operator=(const Settings &) = delete;
};

// The columns of a table, in its order: members of the first of the records that lie `stride` bytes apart.
struct Columns {
  std::vector<cotocoa_column> list;
  // Integers are int, PetscInt of 32 or 64 bits, and ids, which stay below 2^63.
  template <class T> void add(const T &first, std::size_t stride) {
    static_assert(std::is_same_v<T, double> || (std::is_integral_v<T> && (sizeof(T) == 4 || sizeof(T) == 8)));
    const int type = std::is_same_v<T, double> ? COTOCOA_FLOAT64 : sizeof(T) == 4 ? COTOCOA_INT32 : COTOCOA_INT64;
    list.push_back({&first, type, static_cast<std::int64_t>(stride), 1});
  }
  template <class T, std::size_t n> void add(const std::array<T, n> &first, std::size_t stride) {
    for (const auto &item : first) add(item, stride);
  }
};
// What the columns of an empty table point to, and those that no connection takes; nothing reads it.
template <class Record> const Record &front(const std::vector<Record> &records) {
  static const Record none{};
  return records.empty() ? none : records.front();
}
} // namespace

void check_export_settings(const std::string &settings) { Settings{settings}; }
namespace {
bool ends_early(const std::string &option, const std::string &value) {
  for (const char *name : {"-help", "--help", "-version", "--version"})
    if (option == name) return true;
  if (option != "-check_case" && option != "-mesh_only") return false;
  PetscBool on = PETSC_TRUE; // without a value
  return value.empty() || value[0] == '-' || PetscOptionsStringToBool(value.c_str(), &on) || on;
}
} // namespace

struct DataExport::Link {
  std::unique_ptr<Settings> settings; // null: `cotocoa run` started the job and has the plan
  cotocoa_context *context = nullptr;
  bool defined = false;
  V3 electric{}, magnetic{};
  std::vector<double> potential;

  bool wants(const char *name, int step) {
    int wanted = 0;
    cotocoa_error error{};
    check(cotocoa_wants(context, name, step, &wanted, &error), error);
    return wanted;
  }
  static cotocoa_send_options at(int step, double time) {
    auto options = cotocoa_send_defaults();
    options.step = step;
    options.has_time = 1;
    options.time = time;
    return options;
  }
  // Whether a connection reads any of these columns at the step of the last wants. The same on every rank.
  bool needs(const char *name, const Names &columns, const Names &asked) {
    for (std::size_t i = 0; i < columns.size(); ++i)
      for (const auto *column : asked) {
        if (std::strcmp(column, columns[i]) != 0) continue;
        int needed = 0;
        cotocoa_error error{};
        check(cotocoa_rows_needs(context, name, static_cast<int>(i), &needed, &error), error);
        if (needed) return true;
      }
    return false;
  }
  void send_rows(const char *name, int step, double time, const Columns &columns, std::size_t rows) {
    const int lanes = thread_count();
    cotocoa_error error{};
    check(cotocoa_rows_begin(context, name, step, columns.list.data(), 0, nullptr, lanes, &error), error);
    parallel_for(lanes, [&](std::size_t lane) {
      const auto first = rows * lane / lanes, last = rows * (lane + 1) / lanes;
      cotocoa_error failure{};
      check(cotocoa_rows_scan(context, name, static_cast<int>(lane), first, last - first, &failure), failure);
    }, 0);
    const auto options = at(step, time);
    check(cotocoa_publish_rows(context, name, &options, &error), error);
  }
  static std::int64_t first_node(const Mesh &mesh) { return front(mesh.field_nodes).gid; }
  // An array of the given size, of which this rank has or needs the elements first, ..., first + count - 1.
  static cotocoa_grid grid(std::int64_t size, std::int64_t first, std::int64_t count, const char *axis,
                           const char *units) {
    cotocoa_grid result{};
    result.dtype = COTOCOA_FLOAT64;
    result.ndim = 1;
    result.shape[0] = size;
    result.offset[0] = first;
    result.count[0] = count;
    std::strcpy(result.axes[0], axis);
    std::strcpy(result.units, units);
    std::strcpy(result.time_unit, time_unit);
    return result;
  }
  // Whether another program gives a new value; the old one holds until then.
  template <class Values> bool take(const char *name, Values &values, int step, double time, double dt) {
    const auto count = static_cast<std::int64_t>(values.size());
    const auto view = cotocoa_view_f64(values.data(), 1, &count, COTOCOA_ORDER_C);
    const auto options = at(step, time);
    int given = 0;
    cotocoa_error error{};
    check(cotocoa_input(context, name, &options, dt, &view, &given, &error), error);
    for (double value : values)
      require(is_finite(value), std::string("[export] a program gives a nonfinite ") + name + " for step " +
                                    std::to_string(step));
    return given;
  }
  void send_mesh(const Mesh &mesh, int step, double time) {
    const auto &node = front(mesh.field_nodes);
    Columns columns;
    columns.add(node.gid, sizeof node);
    columns.add(node.boundary, sizeof node);
    columns.add(node.x, sizeof node);
    send_rows("mesh", step, time, columns, mesh.field_nodes.size());
  }
  void send_potential(const Mesh &mesh, const double *phi, int step, double time) {
    const std::int64_t count = mesh.owned_nodes;
    const auto view = cotocoa_view_f64(phi, 1, &count, COTOCOA_ORDER_C);
    auto options = at(step, time);
    options.offset[0] = first_node(mesh);
    cotocoa_error error{};
    check(cotocoa_publish(context, "potential", &view, &options, &error), error);
  }
  void send_nodes(const Mesh &mesh, const double *phi, int step, double time) {
    static const double none = 0; // for a rank without nodes
    const auto &node = front(mesh.field_nodes);
    Columns columns;
    columns.add(node.gid, sizeof node);
    columns.add(node.boundary, sizeof node);
    columns.add(node.x, sizeof node);
    columns.add(mesh.field_nodes.empty() ? none : *phi, sizeof *phi);
    send_rows("nodes", step, time, columns, mesh.field_nodes.size());
  }
  void send_cells(const Field &field, int step, double time) {
    const auto &cells = field.mesh.cells;
    struct Values {
      V3 center{};
      std::array<double, 4> potential{};
      double charge_density = 0;
    };
    std::vector<Values> values;
    if (needs("cells", cell_columns, {"x", "y", "z", "potential1", "potential2", "potential3", "potential4",
                                      "charge_density"})) {
      values.resize(cells.size());
      parallel_for(cells.size(), [&](std::size_t i) {
        const auto &c = cells[i];
        auto &v = values[i];
        v.center = c.center();
        for (int k = 0; k < 4; ++k) v.potential[k] = field.potential[c.node[k]];
        const auto &q = field.plasma_load[i];
        v.charge_density = (q[0] + q[1] + q[2] + q[3]) / c.volume;
      });
    }
    const auto &cell = front(cells);
    const auto &value = front(values);
    const auto &electric = front(field.electric);
    Columns columns;
    columns.add(cell.id, sizeof cell);
    columns.add(cell.material, sizeof cell);
    columns.add(value.center, sizeof value);
    columns.add(cell.volume, sizeof cell);
    columns.add(cell.x, sizeof cell);
    columns.add(cell.gid, sizeof cell);
    columns.add(value.potential, sizeof value);
    columns.add(electric, sizeof electric);
    columns.add(value.charge_density, sizeof value);
    send_rows("cells", step, time, columns, cells.size());
  }
  void send_surface(const Field &field, const ParticleSet &particles, int step, double time) {
    const auto &mesh = field.mesh;
    const auto &observables = particles.observables;
    SurfaceFields fields;
    if (needs("surface", surface_columns, {"sigma", "charge", "normal_electric_flux"}))
      fields = surface_fields(field, particles, false); // sums over the ranks
    else
      fields.flux = fields.filtered = fields.sigma = fields.body_sigma = std::vector<double>(mesh.nodes.size());
    struct Face {
      std::uint64_t id = 0;
      int tag = 0;
      V3 center{};
      double area = 0;
      std::array<V3, 3> corner{};
      std::array<PetscInt, 3> node{};
      double sigma = 0, charge = 0, potential = 0, normal_electric_raw = 0, normal_electric_flux = 0, lit_fraction = 0;
    };
    std::vector<Face> faces;
    for (int ci = 0; ci < static_cast<int>(mesh.cells.size()); ++ci)
      for (int side = 0; side < 4; ++side) {
        const auto &c = mesh.cells[ci];
        if (!observable_face(c, side)) continue;
        auto &f = faces.emplace_back();
        f.id = surface_key(c, side);
        f.tag = c.boundary[side];
        f.area = c.area(side);
        for (int k = 0, corner = 0; k < 4; ++k) {
          if (k == side) continue;
          f.corner[corner] = c.x[k];
          f.node[corner++] = c.gid[k];
        }
        f.center = (1. / 3) * (f.corner[0] + f.corner[1] + f.corner[2]);
        const auto values = face_fields(field, fields, ci, side);
        f.sigma = face_sigma(mesh, fields, ci, side);
        f.charge = f.area * f.sigma;
        f.potential = values[0];
        f.normal_electric_raw = values[1];
        f.normal_electric_flux = values[2];
        f.lit_fraction = observables.faces[observables.index(c, side)].lit_fraction;
      }
    const auto &face = front(faces);
    Columns columns;
    columns.add(face.id, sizeof face);
    columns.add(face.tag, sizeof face);
    columns.add(face.center, sizeof face);
    columns.add(face.area, sizeof face);
    columns.add(face.corner, sizeof face);
    columns.add(face.node, sizeof face);
    for (const auto *value : {&face.sigma, &face.charge, &face.potential, &face.normal_electric_raw,
                              &face.normal_electric_flux, &face.lit_fraction})
      columns.add(*value, sizeof face);
    send_rows("surface", step, time, columns, faces.size());
  }
  void send_particles(const ParticleStore &particles, int step, double time) {
    struct Label {
      std::uint64_t id = 0;
      int species = 0;
    };
    std::vector<Label> labels;
    if (needs("particles", particle_columns, {"id", "species"})) {
      labels.resize(particles.size());
      parallel_for(labels.size(), [&](std::size_t i) {
        labels[i] = {particles.record(particles.tag[i]).id, particles.species(i)};
      });
    }
    static const double none = 0; // for a rank without particles
    const auto &label = front(labels);
    Columns columns;
    columns.add(label.id, sizeof label);
    columns.add(label.species, sizeof label);
    for (const auto *vector : {&particles.x, &particles.v})
      for (const auto &component : *vector) columns.add(particles.empty() ? none : component[0], sizeof(double));
    columns.add(particles.empty() ? none : particles.weight[0], sizeof(double));
    send_rows("particles", step, time, columns, particles.size());
  }
};

DataExport::DataExport(int argc, char **argv) try {
  std::string file;
  const char *plan = std::getenv("COTOCOA_PLAN");
  const bool started = plan && *plan;
  for (int i = 1; i < argc; ++i) {
    // These print or write something and end. No program is started then, but one that runs already is waiting.
    if (!started && ends_early(argv[i], i + 1 < argc ? argv[i + 1] : "")) return;
    if (file.empty()) file = CaseArguments::file(argc, argv, i);
  }
  const auto json = file.empty() ? std::string{} : export_settings(file);
  if (!started && json.empty()) return;
  require(!started || json.empty(), "[export] the job already has a CoToCoA configuration; remove the table from the case");
  link = std::make_unique<Link>();
  if (started) return;
  link->settings = std::make_unique<Settings>(json);
  cotocoa_error error{};
  check(cotocoa_export_launch(link->settings->handle, &error), error);
} catch (const std::exception &e) {
  cotocoa_error error{};
  std::snprintf(error.message, sizeof error.message, "%s", e.what());
  cotocoa_export_stop(&error);
}
DataExport::~DataExport() = default;
MPI_Comm DataExport::open() {
  if (!link) return MPI_COMM_WORLD;
  cotocoa_error error{};
  const char *plan = link->settings ? cotocoa_export_plan(link->settings->handle) : nullptr;
  check(cotocoa_open(program, plan, &link->context, &error), error);
  return cotocoa_comm(link->context);
}
void DataExport::define(const Mesh &mesh, int step, double time) {
  if (!link) return;
  // The nodes keep their owners when the cells move to other ranks. Faces, cells and particles do not.
  const auto by_node = [&](const char *units) {
    return Link::grid(mesh.global_nodes, Link::first_node(mesh), mesh.owned_nodes, "node", units);
  };
  const auto grid = by_node("T0/e");
  cotocoa_error error{};
  check(cotocoa_define_grid(link->context, "potential", &grid, &error), error);
  for (const auto &[name, columns] : tables)
    check(cotocoa_define_rows(link->context, name, static_cast<int>(columns.size()), columns.data(), 0, time_unit,
                              &error), error);
  for (const auto &input : inputs) {
    const auto wanted = *input.axis ? by_node(input.units) : Link::grid(3, 0, 3, "", input.units);
    check(cotocoa_define_input(link->context, input.name, &wanted, &error), error);
    // take leaves components that are not selected at zero. A potential has to be given at all nodes.
    std::int64_t first[3], count[3];
    check(cotocoa_input_range(link->context, input.name, first, count, &error), error);
    require(!*input.axis || count[0] == 0 || count[0] == mesh.global_nodes, whole_potential);
  }
  link->potential.resize(mesh.owned_nodes);
  link->defined = true;
  if (link->wants("mesh", step)) link->send_mesh(mesh, step, time);
}
bool DataExport::take_inputs(Field &field, ParticleSet &particles, int step, double time, double dt) {
  if (!link) return false;
  const bool electric = link->take("e0", link->electric, step, time, dt),
             magnetic = link->take("b0", link->magnetic, step, time, dt),
             potential = link->take("potential", link->potential, step, time, dt);
  if (electric) field.set_external_field(link->electric);
  if (magnetic) particles.external_magnetic = link->magnetic;
  if (potential) field.set_external_potential(link->potential);
  return electric || magnetic || potential;
}
bool DataExport::needs_velocities(int step) {
  return link && link->wants("particles", step) && link->needs("particles", particle_columns, {"vx", "vy", "vz"});
}
void DataExport::publish(const Field &field, const ParticleSet &particles, int step, double time) {
  if (!link) return;
  // A receiver that takes the frames in the order of sending has the shape before the potential on it.
  const double *phi;
  PS_PETSC(VecGetArrayRead(field.phi, &phi));
  if (link->wants("nodes", step)) link->send_nodes(field.mesh, phi, step, time);
  if (link->wants("cells", step)) link->send_cells(field, step, time);
  if (link->wants("surface", step)) link->send_surface(field, particles, step, time);
  if (link->wants("particles", step)) link->send_particles(particles.particles, step, time);
  if (link->wants("potential", step)) link->send_potential(field.mesh, phi, step, time);
  PS_PETSC(VecRestoreArrayRead(field.phi, &phi));
}
void DataExport::close() {
  if (!link || !link->context) return;
  cotocoa_error error{};
  if (link->defined) {
    check(cotocoa_flush(link->context, &error), error); // the last steps may still be waiting to be received
    const auto comm = cotocoa_comm(link->context);
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    const double waited = global_max(cotocoa_waited(link->context), comm);
    if (rank == 0) std::cout << "data export: waited " << waited << " s for the other programs\n";
  }
  check(cotocoa_close(link->context, &error), error);
  link.reset();
}
void DataExport::abort(const std::string &message, int rank) {
  if (!link || !link->context) return;
  cotocoa_error error{};
  const int length = std::snprintf(error.message, sizeof error.message, "talus rank %d: %s", rank, message.c_str());
  if (length >= static_cast<int>(sizeof error.message)) std::cerr << message << std::endl; // cut in the report
  cotocoa_abort(link->context, &error);
}
#else
void check_export_settings(const std::string &) {
  throw std::runtime_error("[export] needs a build with CoToCoA: configure with -DTALUS_COTOCOA=<source tree>");
}
struct DataExport::Link {};
DataExport::DataExport(int, char **) {}
DataExport::~DataExport() = default;
MPI_Comm DataExport::open() {
  const char *plan = std::getenv("COTOCOA_PLAN");
  if (plan && *plan) check_export_settings({});
  return MPI_COMM_WORLD;
}
void DataExport::define(const Mesh &, int, double) {}
bool DataExport::take_inputs(Field &, ParticleSet &, int, double, double) { return false; }
bool DataExport::needs_velocities(int) { return false; }
void DataExport::publish(const Field &, const ParticleSet &, int, double) {}
void DataExport::close() {}
void DataExport::abort(const std::string &, int) {}
#endif
} // namespace ps
