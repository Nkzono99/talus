#pragma once
#include "mesh.hpp"
#include "node_solver.hpp"
#include <functional>
#include <memory>

namespace ps {
void configure_initial_guess(KSP, bool production_default);
struct FieldOptions {
  bool neutralizing_background = false;
  bool free_space = false;
  int bem_max_faces = 8192;
  bool bem_matrix_free = false;
  std::map<int, double> floating{}; // tag -> initial total free charge
  bool floating_block_pc = true; // Internal test/control; solver operator is always fully coupled.
  std::map<int, double> reservoir_potential{};
  std::vector<int> reservoir_tags{};
  bool warm_start = false; // Runtime solver policy; appended to preserve aggregate initializers.
  std::vector<double> material_epsilon{}; // Relative permittivity of volume tags 3, 4, ...
  int plane_tag = 0; // Reservoir potential that set_plane_potential may change during the run; 0: none
  // Of volume tags 2, 3, ...: in the volume, and along the faces towards the plasma (per square).
  std::vector<double> conductivity{}, surface_conductivity{};
  double conduction_step = 0; // time that one solve advances the conduction by
};
class Exterior;
class Field {
public:
  const Mesh &mesh;
  Mat stiffness = nullptr, system = nullptr, preconditioner = nullptr;
  // The charge of the nodes is the sum of both loads: of the shares that the ranks have in their nodes, and of what
  // has been added up at the owners of the nodes already. The conducted charge joins it with the next solve.
  Vec load = nullptr, local_load = nullptr;
  Vec rhs = nullptr, phi = nullptr, boundary_values = nullptr, lift = nullptr, local_phi = nullptr;
  Vec volume_weights = nullptr;
  MatNullSpace nullspace = nullptr;
  VecScatter scatter = nullptr;
  KSP ksp = nullptr;
  // Solves in place of ksp when several ranks would run the default conjugate gradients with GAMG.
  std::unique_ptr<NodeSolver> node_solver;
  // Geometric vectors remain unmerged for output and consistent nodal fluxes.
  // P expands one algebraic unknown per conductor to its geometric nodes.
  Mat prolongation = nullptr;
  Vec algebra_phi = nullptr, multiplicity = nullptr;
  PetscInt algebra_nodes = 0, algebra_owned = 0;
  std::map<int, double> floating_charge, floating_potential;
  std::map<int, PetscInt> floating_dof, floating_nodes;
  std::map<PetscInt, int> floating_node_tags;
  std::vector<PetscInt> removed_nodes;
  std::unique_ptr<Exterior> exterior;
  std::vector<V3> electric;
  std::vector<double> potential;
  // Element volume RHS, before surface-sheet loads. Used only by diagnostics.
  std::vector<std::array<double, 4>> plasma_load;
  std::vector<std::array<double, 4>> tagged_load; // of mesh.tagged_cells, with the charge on their faces
  std::vector<PetscInt> fixed;
  double eps_solid;
  std::vector<double> permittivity; // by volume tag
  // Charge that conduction has brought to each node of the dielectrics; null without conduction.
  // What reached an electrode or a floating body is not in here but in the ledger of that surface.
  Vec conducted = nullptr;
  FieldOptions options;
  bool singular = false;
  double neutralizing_charge = 0;
  PetscInt iterations = 0;
  double relative_residual = 0;
  Field(const Mesh &m, double eps = 4, const std::function<double(const Node &)> &bc = {},
        FieldOptions options = {});
  ~Field();
  Field(const Field &) = delete;
  Field &operator=(const Field &) = delete;
  double epsilon(const Cell &c) const { return permittivity[c.material]; }
  // Current per unit field: the integral of a . sigma . b over the cell and its faces towards the plasma.
  double conductance(const Cell &c, const V3 &a, const V3 &b) const;
  void clear_load();
  // Set volume=false for a prescribed surface sheet (not part of plasma RHS).
  void add(const Cell &c, const std::array<double, 4> &q, bool volume = true);
  // Adds the loads of all cells: tagged_load, and plasma_load of the others. Every local node sums up the cells
  // around it in their order, without atomics.
  void add_cell_loads();
  // Moves the shares of the ranks to the owners of the nodes. A solve does what it needs of this.
  void assemble_load();
  void setup_solver(); // collective; the first solve does it at the latest
  void solve();
  std::string solver_name() const;
  // Rebind the local gather after repartition, retaining matrix, KSP and global phi.
  void refresh_mesh();
  void gather();
  // Moves the charge of one step with the field of the last solve, which already allowed for it
  // (backward Euler). Returns this rank's share of what reached the electrodes (tag 0) and each body.
  // surface: what particles left on the faces of the cells; it changes only at the contacts below.
  std::map<int, double> conduct(std::vector<std::array<std::array<double, 4>, 4>> &surface);
  double conducted_charge() const; // this rank's share
  std::vector<double> local_values(Vec nodal) const; // at this rank's nodes, including ghosts
  // Turns the share that this rank has in a value at each of its nodes into the sum over all ranks and over the
  // periodic images of the node. Collective.
  void add_shares(std::vector<double> &nodal) const;
  // By local node: the first one with the same row, that is the node itself or a periodic image. Shares that are
  // added there keep the order of the cells.
  std::vector<int> first_image;
  PetscInt dof(PetscInt geometric) const;
  void restore_potential();
  // Energy of the field and charge of the right-hand side. The shares of the ranks add up to them,
  // the energy outside of the mesh aside.
  double energy() const;
  double energy_share() const;
  double exterior_energy() const; // the same on every rank
  double load_sum() const;
  double load_share() const;
  // Fields with sources outside of the simulation. The following solves add them to its own field, and dielectrics
  // respond to them. Collective. A uniform field is no part of the potential, so that it may lie along a periodic
  // axis; floating conductors cannot follow it there.
  void set_external_field(const V3 &);
  // At the owned nodes, the potential that such a field has in vacuum. It is a part of the potential from then on:
  // that of an electrode adds to it, and a floating conductor finds the potential that keeps its charge.
  void set_external_potential(const std::vector<double> &owned);
  std::vector<V3> external_electric() const; // of both, in vacuum, by cell; empty without them. Collective.
  // Potential of options.plane_tag for the following solves.
  void set_plane_potential(double value);
  // Integral of the outward normal field over that plane, from the nodal balance of the last
  // solve: the charge next to the plane is included, so no extrapolation is needed. Collective.
  double plane_flux() const;
private:
  bool solver_ready = false;
  V3 external_field{};
  Vec external_potential = nullptr;
  Vec external_load = nullptr; // what both add to the right-hand side; null without them
  void update_external();
  std::vector<V3> solver_points; // of the owned rows, until the solver is ready
  Mat without_bodies(Mat) const;
  // The part of Cell that the electric field needs in every step.
  struct GradientCell {
    std::array<int, 4> node{};
    std::array<V3, 4> grad{};
  };
  std::vector<GradientCell> gradient_cells;
  std::vector<double> energy_weights; // by cell: half the permittivity times the volume
  std::vector<PetscInt> plane_nodes; // sorted geometric ids of the whole plane
  std::vector<std::size_t> plane_entries; // 4 * cell + corner of the local cells that touch it
  std::vector<PetscInt> plane_owned;
  std::vector<std::pair<std::size_t, int>> sinks; // owned nodes on an electrode (tag 0) or a body
  // Corners of dielectric faces that lie on an electrode or a body: the solve counts the charge there as
  // charge of the metal, and share of it leaks into the metal in one step.
  struct Contact { std::size_t cell; int face, corner, tag; double share; };
  std::vector<Contact> contacts;
  Vec contact_share = nullptr; // by node; null without contacts
  void set_contact_share();
  // Cells with loads for their nodes, each with the number of its load. For several threads there are also the corners
  // that meet at each local node, in the order of the cells.
  struct Corner { int load, corner; };
  struct LoadedCells {
    struct Cell { int load; std::array<int, 4> node; };
    std::array<std::size_t, 3> made_for{}; // so many cells, tagged cells and nodes
    std::vector<Cell> cells;
    std::vector<std::size_t> offset; // by node, of the corners
    std::vector<Corner> corners;
  };
  // Those that can have charge, where the load of the k-th tagged one has the number of cells + k; and all cells, for
  // conduction and external fields.
  LoadedCells charged_cells, all_cells;
  template <class Number> LoadedCells loaded_cells(Number number) const;
  template <class Load> void add_loads(const LoadedCells &, Vec local, Load load) const;
  void add_local(Vec local, Vec nodal) const; // and clears it
  void add_at_owners(const std::vector<std::array<double, 4>> &loads, Vec nodal); // of all cells
  bool at_owners = false;       // the load of the owners is not zero, on any rank
  bool conducted_added = false; // to it
  void add_conducted();
  void find_electric();
  // Between the nodes of this rank and the values that it exchanges with node_solver: by local node, by owned node
  // and by owned row.
  std::vector<int> local_values_at, owned_values_at, row_values_at;
  std::vector<double> shares, values;
  bool constant_changed = true, start_changed = true;
  void connect_solver();
  void solve_by_team();
  // For add_shares, from its first call on: between the first images among the nodes of the ranks.
  mutable std::unique_ptr<RowExchange> node_sums;
  mutable bool node_sums_connected = false;
  Vec plane_lift = nullptr, fixed_lift = nullptr; // per unit plane potential, and of the other electrodes
};
} // namespace ps
