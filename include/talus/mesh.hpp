#pragma once
#include "types.hpp"
#include <map>
#include <unordered_map>

namespace ps {
// Physical volume tags: 1 plasma, 2 dielectric. Surface tags: 10 lower
// electrode, 11 upper electrode, 20 reflecting/zero-flux wall, 30 interface.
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
  std::array<double, 4> barycentric(const V3 &p) const;
  double barycentric_tolerance(const V3 &p, double floor) const;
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
struct WalkCell {
  V3 x0{};
  std::array<V3, 4> grad{}, neighbor_shift{};
  std::array<int, 4> neighbor_rank{}, neighbor_cell{}, boundary{};
  int material = 1;
  double walk_error_scale = 0;
  WalkCell() = default;
  explicit WalkCell(const Cell &c)
      : x0(c.x[0]), grad(c.grad), neighbor_shift(c.neighbor_shift),
        neighbor_rank(c.neighbor_rank), neighbor_cell(c.neighbor_cell), boundary(c.boundary),
        material(c.material), walk_error_scale(c.walk_error_scale) {}
  std::array<double, 4> barycentric(const V3 &p) const;
  double barycentric_tolerance(const V3 &p, double floor) const;
  V3 outward(int face) const { return (-1.0 / norm(grad[face])) * grad[face]; }
};
inline bool valid_floating_tag(int tag) {
  return tag > 0 && tag != 1 && tag != 2 && tag != 10 && tag != 11 &&
         tag != 20 && tag != 30 && tag != 40 && tag != 50;
}
struct Mesh {
  MPI_Comm comm = MPI_COMM_WORLD;
  int rank = 0, size = 1;
  PetscInt global_nodes = 0, global_cells = 0, owned_nodes = 0;
  PetscInt global_vertices = 0;
  MeshOptions options;
  V3 lower{}, upper{};
  std::vector<Cell> cells;
  // Owned cells, followed by halo_layers of plasma cells of other ranks. The halo
  // holds geometry only: a particle may finish its flight there and is then sent
  // to the owner once, instead of once per rank boundary it crosses.
  std::vector<WalkCell> walk_cells;
  struct CellHome { int rank, cell; };
  std::vector<CellHome> halo_home; // owner of walk_cells[cells.size() + i]
  int halo_layers = 4;
  std::vector<Node> nodes;
  // Algebraic ownership stays fixed when cells/particles are rebalanced.
  std::vector<Node> field_nodes;
  std::vector<PetscInt> cell_offsets;
  // A state saved by another number of ranks is read in equal cell counts, which
  // ignores the particles; the run must rebalance before its first step.
  bool resized_partition = false;
  double hmin = 0;
  void refresh_local_nodes();
  // Collective for more than one rank: the halo is requested from its owners.
  void refresh_walk_cells();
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
