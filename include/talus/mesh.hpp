#pragma once
#include "types.hpp"
#include <algorithm>
#include <map>
#include <unordered_map>

namespace ps {
// Physical volume tags: 1 plasma, 2 dielectric, 3.. dielectrics with their own
// permittivity. Only a face between plasma and a dielectric is an interface;
// two dielectrics in contact share an ordinary interior face. Surface tags: 10 lower
// electrode, 11 upper electrode, 20 reflecting/zero-flux wall, 30 interface.
constexpr int max_material = 999;
inline bool valid_material(int m) { return m >= 1 && m <= max_material; }
inline bool plasma_interface(int a, int b) { return (a == 1) != (b == 1); }
struct RawCell {
  std::array<PetscInt, 4> v{};
  int material = 1;
};
struct RawMesh {
  std::vector<V3> points;
  std::vector<RawCell> cells;
  std::map<std::array<PetscInt, 3>, int> faces;
};
struct Node {
  PetscInt gid;
  V3 x;
  int boundary;
  PetscInt vertex; // Geometric identity; multiple vertices can share a periodic field DOF.
};
// Shared by the full and the traversal cell; inline because every particle
// evaluates them several times per step.
inline std::array<double, 4> cell_barycentric(const V3 &origin, const std::array<V3, 4> &grad,
                                              const V3 &p) {
  // Subtract the cell-local origin before applying the inverse element map.
  const V3 d = p - origin;
  std::array<double, 4> l;
  for (int i = 1; i < 4; ++i) l[i] = dot(grad[i], d);
  l[0] = 1 - l[1] - l[2] - l[3];
  return l;
}
inline double cell_barycentric_tolerance(const V3 &origin, const std::array<V3, 4> &grad,
                                         const V3 &p, double floor) {
  double error = 0;
  for (const auto &g : grad) {
    double scale = 1;
    for (int d = 0; d < 3; ++d) scale += std::abs(g[d]) * (std::abs(p[d]) + std::abs(origin[d]));
    error = std::max(error, 8 * std::numeric_limits<double>::epsilon() * scale);
  }
  require(is_finite(error) && error < .01,
          "Cell coordinates cannot resolve particle positions: translate mesh closer to origin");
  return std::max(floor, error);
}
struct Cell {
  PetscInt id = 0;
  PetscInt order = 0; // Stable global position in the initial Morton ordering.
  std::array<PetscInt, 4> gid{};
  std::array<PetscInt, 4> vertex{};
  std::array<PetscInt, 4> neighbor_order{};
  std::array<V3, 4> x{}, grad{};
  std::array<V3, 4> neighbor_shift{};
  std::array<int, 4> node{}, node_boundary{}, neighbor_rank{}, neighbor_cell{}, boundary{};
  int material = 1;
  double volume = 0;
  // Conservative position-error bound for the walk's inexpensive interior path.
  // Zero (e.g. an unprepared hand-built cell) always takes the checked path.
  double walk_error_scale = 0;
  void geometry();
  std::array<double, 4> barycentric(const V3 &p) const { return cell_barycentric(x[0], grad, p); }
  double barycentric_tolerance(const V3 &p, double floor) const {
    return cell_barycentric_tolerance(x[0], grad, p, floor);
  }
  V3 center() const;
  double area(int face) const { return 3 * volume * norm(grad[face]); }
  V3 outward(int face) const { return (-1.0 / norm(grad[face])) * grad[face]; }
};
struct MeshOptions {
  std::array<int, 3> periodic{};
  std::vector<int> floating_tags{};
  std::vector<int> reservoir_tags{};
};
// Compact traversal view. Cell remains the public construction/I/O/FEM record;
// this derived cache is rebuilt with local nodes after topology/ownership edits.
// Gradients are stored by component so that the four faces are evaluated
// together; the vector kernels read the first two cache lines, trace_to_event the rest.
struct alignas(64) WalkCell {
  std::array<std::array<double, 4>, 3> slope{}; // slope[component][face]
  V3 x0{};
  double walk_error_scale = 0;
  std::array<int, 4> neighbor_rank{}, neighbor_cell{}, boundary{};
  int material = 1;
  int shifted = 0; // any nonzero neighbor_shift
  std::array<V3, 4> neighbor_shift{};
  WalkCell() = default;
  explicit WalkCell(const Cell &c)
      : x0(c.x[0]), walk_error_scale(c.walk_error_scale), neighbor_rank(c.neighbor_rank),
        neighbor_cell(c.neighbor_cell), boundary(c.boundary), material(c.material),
        neighbor_shift(c.neighbor_shift) {
    for (int i = 0; i < 4; ++i)
      for (int d = 0; d < 3; ++d) {
        slope[d][i] = c.grad[i][d];
        if (neighbor_shift[i][d] != 0) shifted = 1;
      }
  }
  // grad(face) . p for the four faces, in the operation order of dot().
  std::array<double, 4> slopes(const V3 &p) const {
    std::array<double, 4> l;
    for (int i = 0; i < 4; ++i) l[i] = slope[0][i] * p[0] + slope[1][i] * p[1] + slope[2][i] * p[2];
    return l;
  }
  std::array<double, 4> barycentric(const V3 &p) const {
    auto l = slopes(p - x0);
    l[0] = 1 - l[1] - l[2] - l[3];
    return l;
  }
  double barycentric_tolerance(const V3 &p, double floor) const {
    std::array<V3, 4> grad;
    for (int i = 0; i < 4; ++i) grad[i] = {slope[0][i], slope[1][i], slope[2][i]};
    return cell_barycentric_tolerance(x0, grad, p, floor);
  }
  V3 outward(int face) const {
    const V3 grad{slope[0][face], slope[1][face], slope[2][face]};
    return (-1.0 / norm(grad)) * grad;
  }
};
inline bool valid_floating_tag(int tag) {
  return tag > 0 && tag != 1 && tag != 2 && tag != 10 && tag != 11 &&
         tag != 20 && tag != 30 && tag != 40 && tag != 50;
}
// The other ranks that flights can go to at first, and those that can send some here; ascending. Something goes to
// the near ones in almost every step.
struct FlightNeighbors {
  std::vector<int> targets, sources, near_targets, near_sources;
  bool operator==(const FlightNeighbors &other) const {
    return targets == other.targets && sources == other.sources && near_targets == other.near_targets &&
           near_sources == other.near_sources;
  }
};

struct Mesh {
  MPI_Comm comm = MPI_COMM_WORLD;
  int rank = 0, size = 1;
  PetscInt global_nodes = 0, global_cells = 0, owned_nodes = 0;
  PetscInt global_vertices = 0;
  MeshOptions options;
  V3 lower{}, upper{};
  std::vector<Cell> cells;
  std::vector<int> tagged_cells; // with a tagged face; the others carry no surface charge
  // Owned cells, followed by halo_layers of plasma cells of other ranks. The halo
  // holds geometry only: a particle may finish its flight there and is then sent
  // to the owner once, instead of once per rank boundary it crosses.
  std::vector<WalkCell> walk_cells;
  // By walk cell and face: the walk cell behind a face that a flight passes without any further action,
  // and -1 where trace_to_event has to look closer.
  std::vector<std::array<int, 4>> walk_links;
  struct CellHome { int rank, cell; };
  std::vector<CellHome> halo_home; // owner of walk_cells[cells.size() + i]
  int halo_layers = 4;
  static constexpr int near_layers = 2; // whose owners get flights in almost every step
  FlightNeighbors flight_neighbors;
  std::vector<Node> nodes;
  // Algebraic ownership stays fixed when cells/particles are rebalanced.
  std::vector<Node> field_nodes;
  std::vector<PetscInt> cell_offsets;
  // A state saved by another number of ranks is read in equal cell counts, which
  // ignores the particles; the run must rebalance before its first step.
  bool resized_partition = false;
  double hmin = 0;
  void refresh_local_nodes();
  // Also finds the tagged cells. Collective for more than one rank: the halo is requested from its owners.
  void refresh_walk_cells();
private:
  void link_walk_cells();
  void find_flight_neighbors(std::size_t near_halo); // so many cells of the halo lie near this rank
};
RawMesh make_slab(int n, double amplitude = 0, double grading = 1, bool dielectric = true);
namespace detail {
V3 slab_point(int i, int j, int k, int n, double amplitude, double grading, bool dielectric);
}
RawMesh read_gmsh(const std::string &path);
void write_gmsh(const RawMesh &mesh, const std::string &path);
// Retag only the outer, positively oriented boundary shell; retain hole walls.
void mark_free_space_boundary(RawMesh &);
void mark_free_space_boundary(Mesh &);
// Root mesh is consumed and released; nonroot input must be empty.
Mesh distribute(RawMesh mesh, MPI_Comm comm = MPI_COMM_WORLD, MeshOptions options = {});
// Distributed generation, Morton sort and face/node directories; no root mesh.
Mesh distribute_slab(int n, double amplitude, double grading, bool dielectric, MPI_Comm comm,
                     MeshOptions options = {}, bool free_space = false);
} // namespace ps
