#include "talus/options.hpp"
#include "talus/field.hpp"
#include "talus/exterior.hpp"
#include "talus/distributed.hpp"
#include "talus/parallel.hpp"
#include "talus/phases.hpp"
#include <algorithm>
#include <numeric>
#include <optional>
#include <set>
#include <unordered_map>

namespace ps {
void configure_initial_guess(KSP solver, bool production_default) {
  const char *prefix = nullptr, *type = nullptr;
  PS_PETSC(KSPGetOptionsPrefix(solver, &prefix));
  PS_PETSC(KSPGetType(solver, &type));
  const std::string option = "-" + std::string(prefix ? prefix : "") + "ksp_initial_guess_nonzero";
  PetscBool set = PETSC_FALSE, value = PETSC_FALSE;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, option.c_str(), &value, &set));
  const bool uses_guess = std::string(type) != KSPPREONLY;
  require(!(set && value && !uses_guess), option + " true is incompatible with preonly; use false or an iterative KSP");
  if (!set && production_default)
    PS_PETSC(KSPSetInitialGuessNonzero(solver, uses_guess ? PETSC_TRUE : PETSC_FALSE));
}
PetscInt Field::dof(PetscInt gid) const {
  const auto body = floating_node_tags.find(gid);
  if (body != floating_node_tags.end()) return floating_dof.at(body->second);
  return gid - (std::lower_bound(removed_nodes.begin(), removed_nodes.end(), gid) - removed_nodes.begin());
}
Field::Field(const Mesh &m, double eps, const std::function<double(const Node &)> &bc,
             FieldOptions opts)
    : mesh(m), eps_solid(eps), options(opts) {
  permittivity = {1, 1, eps};
  permittivity.insert(permittivity.end(), options.material_epsilon.begin(), options.material_epsilon.end());
  for (double value : permittivity)
    require(is_finite(value) && value > 0, "Dielectric relative permittivity must be positive");
  int highest = 1;
  for (const auto &c : mesh.cells) highest = std::max(highest, c.material);
  // Collective: every rank must throw, or the others would wait in PETSc.
  highest = static_cast<int>(global_max(highest, mesh.comm));
  require(highest < static_cast<int>(permittivity.size()),
          "No relative permittivity for volume tag " + std::to_string(highest) + "; set -material_epsilon");
  bool conducts = false;
  for (auto *list : {&options.conductivity, &options.surface_conductivity}) {
    require(list->size() <= permittivity.size() - 2, "Conductivity given for a volume tag without a permittivity");
    for (double value : *list) {
      require(is_finite(value) && value >= 0, "Conductivity must be nonnegative");
      conducts = conducts || value > 0;
    }
    list->resize(permittivity.size() - 2);
  }
  require(!conducts || (is_finite(options.conduction_step) && options.conduction_step > 0),
          "Conduction needs a positive time step");
  for (const auto &body : options.floating) {
    require(valid_floating_tag(body.first), "Floating tag collides with a reserved tag");
    require(is_finite(body.second), "Nonfinite floating initial charge");
  }
  struct Member { PetscInt gid; int tag; };
  std::map<PetscInt, int> local_members;
  std::vector<Member> reservoir_members;
  for (const auto &entry : options.reservoir_potential) {
    require(is_finite(entry.second), "Nonfinite reservoir potential");
    require(!options.free_space || entry.first != 50,
            "Reservoir Dirichlet potential on tag 50 is incompatible with free_space BEM");
  }
  for (const auto &c : mesh.cells)
    for (int f = 0; f < 4; ++f) {
      const int tag = c.boundary[f];
      require(tag == 0 || tag == 10 || tag == 11 || tag == 20 || tag == 30 || tag == 40 ||
                  tag == 50 || options.floating.count(tag) ||
                  std::find(options.reservoir_tags.begin(), options.reservoir_tags.end(), tag) != options.reservoir_tags.end(),
              "Undeclared boundary tag; declare a floating or inflow tag");
      if (options.reservoir_potential.count(tag)) {
        require(c.material == 1 && c.neighbor_rank[f] < 0,
                "Reservoir potential requires an exterior plasma boundary");
        for (int i = 0; i < 4; ++i) if (i != f) reservoir_members.push_back({c.gid[i], tag});
      }
      if (!options.floating.count(tag)) continue;
      require(c.neighbor_rank[f] < 0, "Floating conductor must be a hole boundary");
      for (int i = 0; i < 4; ++i) if (i != f) {
        require(c.node_boundary[i] != 10 && c.node_boundary[i] != 11,
                "Floating conductor touches a fixed-potential boundary");
        const auto member = local_members.emplace(c.gid[i], tag);
        require(member.second || member.first->second == tag,
                "Different floating conductors share a node");
      }
    }
  if (!options.floating.empty()) {
    std::vector<Member> members;
    for (const auto &entry : local_members) members.push_back({entry.first, entry.second});
    for (const auto &member : allgather_records(members, mesh.comm)) {
      const auto entry = floating_node_tags.emplace(member.gid, member.tag);
      require(entry.second || entry.first->second == member.tag,
              "Different floating conductors share a periodic/geometric node");
    }
    std::map<int, PetscInt> representative;
    for (const auto &entry : floating_node_tags) {
      ++floating_nodes[entry.second];
      if (!representative.emplace(entry.second, entry.first).second)
        removed_nodes.push_back(entry.first);
    }
    for (const auto &body : options.floating) {
      require(representative.count(body.first), "Floating tag is absent from the mesh: " + std::to_string(body.first));
      const auto gid = representative.at(body.first);
      floating_dof[body.first] = gid - (std::lower_bound(removed_nodes.begin(), removed_nodes.end(), gid) - removed_nodes.begin());
    }
    for (const auto &c : mesh.cells)
      for (int f = 0; f < 4; ++f)
        if (c.boundary[f] == 10 || c.boundary[f] == 11 || c.boundary[f] == 50)
          for (int i = 0; i < 4; ++i) if (i != f)
            require(!floating_node_tags.count(c.gid[i]),
                    "Floating conductor touches a Dirichlet/open boundary");
  }
  require(options.plane_tag == 0 || (options.reservoir_potential.count(options.plane_tag) &&
              !options.free_space && !options.neutralizing_background),
          "A plane with a variable potential needs a reservoir potential, without free_space or a background");
  std::map<PetscInt, double> reservoir_nodes;
  if (!options.reservoir_potential.empty()) {
    std::set<int> present;
    for (const auto &member : allgather_records(reservoir_members, mesh.comm)) {
      const double value = options.reservoir_potential.at(member.tag);
      const auto inserted = reservoir_nodes.emplace(member.gid, value);
      require(inserted.second || inserted.first->second == value,
              "Conflicting reservoir potentials on a shared node");
      require(!floating_node_tags.count(member.gid), "Floating conductor touches a reservoir potential");
      present.insert(member.tag);
      if (member.tag == options.plane_tag) plane_nodes.push_back(member.gid);
    }
    std::sort(plane_nodes.begin(), plane_nodes.end());
    plane_nodes.erase(std::unique(plane_nodes.begin(), plane_nodes.end()), plane_nodes.end());
    for (const auto &entry : options.reservoir_potential)
      require(present.count(entry.first), "Reservoir potential tag is absent from the mesh");
  }
  algebra_nodes = mesh.global_nodes - static_cast<PetscInt>(removed_nodes.size());
  algebra_owned = mesh.owned_nodes;
  for (const auto &node : mesh.field_nodes)
    if (std::binary_search(removed_nodes.begin(), removed_nodes.end(), node.gid)) --algebra_owned;
  floating_charge = options.floating;
  PS_PETSC(MatCreate(mesh.comm, &stiffness));
  PS_PETSC(MatSetSizes(stiffness, algebra_owned, algebra_owned, algebra_nodes, algebra_nodes));
  PS_PETSC(MatSetType(stiffness, MATAIJ));
  std::vector<PetscInt> rows(16 * mesh.cells.size()), cols(rows.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) {
        rows[16 * ci + 4 * i + j] = dof(c.gid[i]);
        cols[16 * ci + 4 * i + j] = dof(c.gid[j]);
      }
  });
  PS_PETSC(MatSetPreallocationCOO(stiffness, static_cast<PetscCount>(rows.size()), rows.data(),
                                  cols.data()));
  std::vector<PetscInt>().swap(rows);
  std::vector<PetscInt>().swap(cols);
  std::vector<PetscScalar> values(16 * mesh.cells.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        values[16 * ci + 4 * i + j] = epsilon(c) * c.volume * dot(c.grad[i], c.grad[j]);
    if (conducts && c.material > 1)
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
          values[16 * ci + 4 * i + j] += options.conduction_step * conductance(c, c.grad[i], c.grad[j]);
  });
  PS_PETSC(MatSetValuesCOO(stiffness, values.data(), ADD_VALUES));
  std::vector<PetscScalar>().swap(values);
  PS_PETSC(MatSetOption(stiffness, MAT_SYMMETRIC, PETSC_TRUE));
  PS_PETSC(MatCreateVecs(stiffness, &algebra_phi, &rhs));
  if (options.floating.empty()) {
    phi = algebra_phi;
    PS_PETSC(VecDuplicate(phi, &load));
  } else {
    PS_PETSC(VecCreateMPI(mesh.comm, mesh.owned_nodes, mesh.global_nodes, &phi));
    PS_PETSC(VecDuplicate(phi, &load));
    PS_PETSC(MatCreate(mesh.comm, &prolongation));
    PS_PETSC(MatSetSizes(prolongation, mesh.owned_nodes, algebra_owned, mesh.global_nodes, algebra_nodes));
    PS_PETSC(MatSetType(prolongation, MATAIJ));
    std::vector<PetscInt> r, c;
    for (const auto &node : mesh.field_nodes) { r.push_back(node.gid); c.push_back(dof(node.gid)); }
    std::vector<double> ones(r.size(), 1.);
    PS_PETSC(MatSetPreallocationCOO(prolongation, r.size(), r.data(), c.data()));
    PS_PETSC(MatSetValuesCOO(prolongation, ones.data(), INSERT_VALUES));
    PS_PETSC(VecDuplicate(algebra_phi, &multiplicity));
    PS_PETSC(VecSet(phi, 1.));
    PS_PETSC(MatMultTranspose(prolongation, phi, multiplicity));
  }
  PS_PETSC(VecDuplicate(algebra_phi, &boundary_values));
  PS_PETSC(VecDuplicate(algebra_phi, &lift));
  PS_PETSC(VecSet(algebra_phi, 0));
  PS_PETSC(VecSet(phi, 0));
  PS_PETSC(VecSet(boundary_values, 0));
  if (conducts) {
    PS_PETSC(VecDuplicate(phi, &conducted));
    PS_PETSC(VecSet(conducted, 0));
  }
  PetscInt start, end;
  PS_PETSC(VecGetOwnershipRange(algebra_phi, &start, &end));
  static_assert(sizeof(V3) == 3 * sizeof(PetscReal), "PCSetCoordinates reads the points as numbers");
  for (std::size_t i = 0; i < mesh.field_nodes.size(); ++i) {
    const auto &node = mesh.field_nodes[i];
    if (const auto body = floating_node_tags.find(node.gid); body != floating_node_tags.end())
      sinks.emplace_back(i, body->second);
    if (std::binary_search(removed_nodes.begin(), removed_nodes.end(), node.gid)) continue;
    const auto gid = dof(node.gid);
    require(gid >= start && gid < end, "Invalid reduced node ownership");
    solver_points.push_back(node.x);
    const auto reservoir = reservoir_nodes.find(node.gid);
    if (node.boundary == 10 || node.boundary == 11 || reservoir != reservoir_nodes.end()) {
      double value = bc ? bc(node) : 0.;
      if (reservoir != reservoir_nodes.end()) {
        if ((node.boundary == 10 || node.boundary == 11) && !options.reservoir_potential.count(node.boundary))
          require(value == reservoir->second, "Conflicting electrode/reservoir potentials on a shared node");
        value = reservoir->second;
      }
      require(is_finite(value), "Nonfinite Dirichlet potential");
      fixed.push_back(gid);
      sinks.emplace_back(i, 0);
      if (std::binary_search(plane_nodes.begin(), plane_nodes.end(), node.gid)) plane_owned.push_back(gid);
      PS_PETSC(VecSetValue(boundary_values, gid, value, INSERT_VALUES));
    }
  }
  require(solver_points.size() == static_cast<std::size_t>(algebra_owned), "Invalid node ownership");
  PS_PETSC(VecAssemblyBegin(boundary_values));
  PS_PETSC(VecAssemblyEnd(boundary_values));
  PS_PETSC(MatMult(stiffness, boundary_values, lift));
  if (options.plane_tag) {
    PS_PETSC(VecDuplicate(lift, &plane_lift));
    PS_PETSC(VecDuplicate(lift, &fixed_lift));
    Vec values;
    PS_PETSC(VecDuplicate(boundary_values, &values));
    const auto count = static_cast<PetscInt>(plane_owned.size());
    for (const bool plane : {true, false}) {
      if (plane) PS_PETSC(VecSet(values, 0));
      else PS_PETSC(VecCopy(boundary_values, values));
      const std::vector<PetscScalar> set(plane_owned.size(), plane ? 1. : 0.);
      PS_PETSC(VecSetValues(values, count, plane_owned.data(), set.data(), INSERT_VALUES));
      PS_PETSC(VecAssemblyBegin(values));
      PS_PETSC(VecAssemblyEnd(values));
      PS_PETSC(MatMult(stiffness, values, plane ? plane_lift : fixed_lift));
    }
    PS_PETSC(VecDestroy(&values));
    set_plane_potential(options.reservoir_potential.at(options.plane_tag));
  }
  if (options.free_space) {
    require(!options.neutralizing_background,
            "Free-space Poisson needs no neutralizing background");
    PS_PETSC(MatZeroRowsColumns(stiffness, fixed.size(), fixed.data(), 1., nullptr, nullptr));
    exterior = std::make_unique<Exterior>(mesh, stiffness, without_bodies(stiffness), std::move(solver_points), algebra_phi, rhs,
                                          options.bem_max_faces, options.bem_matrix_free, fixed,
                                          [this](PetscInt gid) { return dof(gid); }, options.warm_start);
    refresh_mesh();
    if (conducted) set_contact_share();
    clear_load();
    return;
  }
  // The uneliminated matrix is needed only for the already-computed lift.
  // Without floating bodies, keep one sparse matrix throughout the solve.
  system = stiffness;
  stiffness = nullptr;
  PS_PETSC(MatZeroRowsColumns(system, static_cast<PetscInt>(fixed.size()), fixed.data(), 1.,
                              nullptr, nullptr));
  singular = global_sum(static_cast<double>(fixed.size()), mesh.comm) == 0;
  PS_PETSC(MatSetOption(system, MAT_SPD, singular ? PETSC_FALSE : PETSC_TRUE));
  if (singular) {
    PS_PETSC(MatNullSpaceCreate(mesh.comm, PETSC_TRUE, 0, nullptr, &nullspace));
    PS_PETSC(MatSetNullSpace(system, nullspace));
    PS_PETSC(MatSetTransposeNullSpace(system, nullspace));
    PS_PETSC(VecDuplicate(algebra_phi, &volume_weights));
    PS_PETSC(VecSet(volume_weights, 0));
    for (const auto &c : mesh.cells) {
      std::array<double, 4> w;
      w.fill(c.volume / 4);
      std::array<PetscInt, 4> ids;
      for (int i = 0; i < 4; ++i) ids[i] = dof(c.gid[i]);
      PS_PETSC(VecSetValues(volume_weights, 4, ids.data(), w.data(), ADD_VALUES));
    }
    PS_PETSC(VecAssemblyBegin(volume_weights));
    PS_PETSC(VecAssemblyEnd(volume_weights));
  }
  MatNullSpace near_null = nullptr;
  PS_PETSC(MatNullSpaceCreate(mesh.comm, PETSC_TRUE, 0, nullptr, &near_null));
  PS_PETSC(MatSetNearNullSpace(system, near_null));
  PS_PETSC(MatNullSpaceDestroy(&near_null));
  if (!floating_dof.empty() && options.floating_block_pc) preconditioner = without_bodies(system);
  PS_PETSC(KSPCreate(mesh.comm, &ksp));
  PS_PETSC(KSPSetOperators(ksp, system, preconditioner ? preconditioner : system));
  PS_PETSC(KSPSetType(ksp, KSPCG));
  PS_PETSC(KSPSetNormType(ksp, KSP_NORM_UNPRECONDITIONED));
  PS_PETSC(KSPSetTolerances(ksp, 1e-11, 1e-13, PETSC_DEFAULT, 2000));
  PC pc;
  PS_PETSC(KSPGetPC(ksp, &pc));
  PS_PETSC(PCSetType(pc, PCGAMG));
  PS_PETSC(PCSetCoordinates(pc, 3, algebra_owned, reinterpret_cast<PetscReal *>(solver_points.data())));
  PS_PETSC(KSPSetFromOptions(ksp));
  PetscInt direct_max_dofs=0;
  PS_PETSC(ps::OptionsGetInt(nullptr,nullptr,"-direct_max_dofs",&direct_max_dofs,nullptr));
  require(direct_max_dofs>=0,"-direct_max_dofs must be nonnegative");
  const char *pc_type=nullptr;PS_PETSC(PCGetType(pc,&pc_type));
  PetscInt direct_rows=0;PS_PETSC(MatGetSize(system,&direct_rows,nullptr));
  require(direct_max_dofs==0||(std::string(pc_type)!=PCLU&&std::string(pc_type)!=PCCHOLESKY)||direct_rows<=direct_max_dofs,"Direct solver exceeds -direct_max_dofs");
  configure_initial_guess(ksp, options.warm_start);
  record_solver_options(ksp);
  PS_PETSC(KSPSetErrorIfNotConverged(ksp, PETSC_TRUE));
  refresh_mesh();
  if (conducted) set_contact_share();
  clear_load();
}
// A copy of the matrix for the multigrid. The physical operator stays coupled; the multigrid sees the symmetric positive
// definite block diagonal of it, the volume and each floating body by itself. That avoids a squared graph with
// O(N_body_nodes^2) edges around one body.
Mat Field::without_bodies(Mat matrix) const {
  Mat copy;
  PS_PETSC(MatDuplicate(matrix, MAT_COPY_VALUES, &copy));
  if (floating_dof.empty() || !options.floating_block_pc) return copy;
  PS_PETSC(MatSetNullSpace(copy, nullptr));
  PS_PETSC(MatSetTransposeNullSpace(copy, nullptr));
  PetscInt start, end;
  PS_PETSC(MatGetOwnershipRange(matrix, &start, &end));
  std::vector<PetscInt> bodies;
  for (const auto &body : floating_dof)
    if (body.second >= start && body.second < end) bodies.push_back(body.second);
  Vec diagonal;
  PS_PETSC(VecDuplicate(algebra_phi, &diagonal));
  PS_PETSC(MatGetDiagonal(matrix, diagonal));
  std::vector<double> values(bodies.size());
  PS_PETSC(VecGetValues(diagonal, bodies.size(), bodies.data(), values.data()));
  PS_PETSC(VecDestroy(&diagonal));
  PS_PETSC(MatZeroRowsColumns(copy, bodies.size(), bodies.data(), 1., nullptr, nullptr));
  for (std::size_t i = 0; i < bodies.size(); ++i)
    PS_PETSC(MatSetValue(copy, bodies[i], bodies[i], values[i], INSERT_VALUES));
  PS_PETSC(MatAssemblyBegin(copy, MAT_FINAL_ASSEMBLY));
  PS_PETSC(MatAssemblyEnd(copy, MAT_FINAL_ASSEMBLY));
  PS_PETSC(MatEliminateZeros(copy, PETSC_TRUE));
  PS_PETSC(MatSetOption(copy, MAT_SPD, PETSC_TRUE));
  return copy;
}
void Field::refresh_mesh() {
  if (scatter) assemble_load(); // the cells may have moved, and with them the shares of this rank
  PS_PETSC(VecScatterDestroy(&scatter));
  PS_PETSC(VecDestroy(&local_load));
  PS_PETSC(VecDestroy(&local_phi));
  std::vector<PetscInt> local_ids;
  for (const auto &node : mesh.nodes)
    local_ids.push_back(node.gid);
  PS_PETSC(VecCreateSeq(PETSC_COMM_SELF, static_cast<PetscInt>(local_ids.size()), &local_phi));
  PS_PETSC(VecDuplicate(local_phi, &local_load));
  PS_PETSC(VecSet(local_load, 0));
  IS is;
  PS_PETSC(ISCreateGeneral(PETSC_COMM_SELF, static_cast<PetscInt>(local_ids.size()),
                           local_ids.data(), PETSC_COPY_VALUES, &is));
  PS_PETSC(VecScatterCreate(phi, is, local_phi, nullptr, &scatter));
  PS_PETSC(ISDestroy(&is));
  node_sums_connected = false;
  std::unordered_map<PetscInt, int> first;
  first_image.clear();
  for (const auto row : local_ids) first_image.push_back(first.emplace(row, mpi_count(first_image.size())).first->second);
  std::vector<std::size_t> number(mesh.cells.size());
  std::iota(number.begin(), number.end(), 0);
  all_cells = {}; // made when it is needed
  for (std::size_t k = 0; k < mesh.tagged_cells.size(); ++k) number[mesh.tagged_cells[k]] = mesh.cells.size() + k;
  charged_cells = loaded_cells([&](std::size_t c) {
    return mesh.cells[c].material == 1 || number[c] != c ? std::optional(number[c]) : std::nullopt;
  });
  plane_entries.clear();
  if (!plane_nodes.empty())
    for (std::size_t c = 0; c < mesh.cells.size(); ++c)
      for (int i = 0; i < 4; ++i)
        if (std::binary_search(plane_nodes.begin(), plane_nodes.end(), mesh.cells[c].gid[i])) {
          require(mesh.cells[c].material == 1, "Only plasma may touch a plane with a variable potential");
          plane_entries.push_back(4 * c + i);
        }
  gradient_cells.clear();
  energy_weights.clear();
  for (const auto &c : mesh.cells) {
    gradient_cells.push_back({c.node, c.grad});
    energy_weights.push_back(.5 * epsilon(c) * c.volume);
  }
  electric.resize(mesh.cells.size());
  potential.resize(mesh.nodes.size());
  contacts.clear();
  if (contact_share) {
    const auto share = local_values(contact_share);
    for (std::size_t ci = 0; ci < mesh.cells.size(); ++ci) {
      const auto &c = mesh.cells[ci];
      for (int f = 0; f < 4; ++f)
        for (int i = 0; i < 4; ++i)
          if (c.material == 1 && c.boundary[f] == 30 && i != f && share[c.node[i]] > 0) {
            const auto body = floating_node_tags.find(c.gid[i]);
            contacts.push_back({ci, f, i, body == floating_node_tags.end() ? 0 : body->second, share[c.node[i]]});
          }
    }
  }
  if (node_solver) connect_solver();
  gather();
}
void Field::set_plane_potential(double value) {
  constant_changed = true;
  require(options.plane_tag && is_finite(value), "Invalid plane potential");
  const std::vector<PetscScalar> values(plane_owned.size(), value);
  PS_PETSC(VecSetValues(boundary_values, static_cast<PetscInt>(plane_owned.size()), plane_owned.data(), values.data(),
                        INSERT_VALUES));
  PS_PETSC(VecAssemblyBegin(boundary_values));
  PS_PETSC(VecAssemblyEnd(boundary_values));
  // A function of the value alone, so that a restart rebuilds the same right-hand side.
  PS_PETSC(VecWAXPY(lift, value, plane_lift, fixed_lift));
}
void Field::set_external_field(const V3 &value) {
  for (double x : value) require(is_finite(x), "Nonfinite external electric field");
  require(options.floating.empty(), "[export] e0: floating conductors cannot respond to a uniform external field; "
                                    "give its potential instead (to = \"potential\")");
  external_field = value;
  update_external();
}
void Field::set_external_potential(const std::vector<double> &owned) {
  if (!external_potential) PS_PETSC(VecDuplicate(phi, &external_potential));
  require(owned.size() == static_cast<std::size_t>(mesh.owned_nodes), "Invalid size of an external potential");
  PetscScalar *values;
  PS_PETSC(VecGetArrayWrite(external_potential, &values));
  std::copy(owned.begin(), owned.end(), values);
  PS_PETSC(VecRestoreArrayWrite(external_potential, &values));
  update_external();
}
std::vector<V3> Field::external_electric() const {
  if (!external_load) return {};
  std::vector<V3> result(mesh.cells.size(), external_field);
  if (!external_potential) return result;
  const auto given = local_values(external_potential);
  for (std::size_t ci = 0; ci < result.size(); ++ci)
    for (int i = 0; i < 4; ++i) result[ci] = result[ci] - given[mesh.cells[ci].node[i]] * mesh.cells[ci].grad[i];
  return result;
}
// With phi the potential of the plasma and of external_potential, E = external_field - grad phi. Gauss' law
// div(eps E) = rho + div(E_vacuum), where E_vacuum is the external field as it is given, puts
//   integral of grad N . (eps external_field - E_vacuum), and dt sigma external_field where charge is conducted,
// on the right-hand side. The fixed nodes carry their part of external_potential to the other side, like lift.
void Field::update_external() {
  const PhaseScope scope(Phase::assemble);
  require(!options.plane_tag, "[export] the outer sheath knows no external electric field (e0, potential)");
  if (!external_load) PS_PETSC(VecDuplicate(rhs, &external_load));
  const auto vacuum = external_electric();
  Vec sum;
  PS_PETSC(VecDuplicate(phi, &sum));
  PS_PETSC(VecSet(sum, 0));
  std::vector<double> fixed_values(mesh.nodes.size());
  if (external_potential) {
    const PetscScalar *given;
    PetscScalar *values;
    PS_PETSC(VecGetArrayRead(external_potential, &given));
    PS_PETSC(VecGetArray(sum, &values));
    for (const auto &[node, tag] : sinks)
      if (tag == 0) values[node] = given[node];
    PS_PETSC(VecRestoreArray(sum, &values));
    PS_PETSC(VecRestoreArrayRead(external_potential, &given));
    fixed_values = local_values(sum);
  }
  std::vector<std::array<double, 4>> loads(mesh.cells.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    auto known = external_field; // the part of E that the solution does not contain
    for (int i = 0; i < 4; ++i) known = known - fixed_values[c.node[i]] * c.grad[i];
    const auto source = epsilon(c) * known - vacuum[ci];
    for (int i = 0; i < 4; ++i) {
      loads[ci][i] = c.volume * dot(c.grad[i], source);
      if (conducted && c.material > 1) loads[ci][i] += options.conduction_step * conductance(c, c.grad[i], known);
    }
  });
  PS_PETSC(VecSet(sum, 0));
  add_at_owners(loads, sum);
  if (prolongation) PS_PETSC(MatMultTranspose(prolongation, sum, external_load));
  else PS_PETSC(VecCopy(sum, external_load));
  // The solves add external_load after they have set the given potentials of the fixed rows.
  constant_changed = true;
  std::vector<PetscScalar> values(fixed.size());
  if (external_potential) {
    Vec given = external_potential;
    if (prolongation) {
      PS_PETSC(VecDuplicate(external_load, &given));
      PS_PETSC(MatMultTranspose(prolongation, external_potential, given));
    }
    PS_PETSC(VecGetValues(given, static_cast<PetscInt>(fixed.size()), fixed.data(), values.data()));
    if (exterior) exterior->set_external_potential(given);
    if (prolongation) PS_PETSC(VecDestroy(&given));
  }
  PetscInt first;
  PetscScalar *rows;
  PS_PETSC(VecGetOwnershipRange(external_load, &first, nullptr));
  PS_PETSC(VecGetArray(external_load, &rows));
  for (std::size_t i = 0; i < fixed.size(); ++i) rows[fixed[i] - first] = values[i];
  PS_PETSC(VecRestoreArray(external_load, &rows));
  PS_PETSC(VecDestroy(&sum));
}
double Field::plane_flux() const {
  double sum = 0;
  for (const auto entry : plane_entries) {
    const auto &c = mesh.cells[entry / 4];
    const int i = entry % 4;
    sum += epsilon(c) * c.volume * dot(c.grad[i], electric[entry / 4]) + plasma_load[entry / 4][i];
  }
  return global_sum(sum, mesh.comm);
}
Field::~Field() {
  exterior.reset();
  VecScatterDestroy(&scatter);
  VecDestroy(&local_load);
  VecDestroy(&local_phi);
  KSPDestroy(&ksp);
  VecDestroy(&load);
  VecDestroy(&conducted);
  VecDestroy(&contact_share);
  VecDestroy(&rhs);
  if (algebra_phi != phi) VecDestroy(&algebra_phi);
  VecDestroy(&multiplicity);
  MatDestroy(&prolongation);
  VecDestroy(&phi);
  VecDestroy(&boundary_values);
  VecDestroy(&lift);
  VecDestroy(&plane_lift);
  VecDestroy(&fixed_lift);
  VecDestroy(&external_potential);
  VecDestroy(&external_load);
  VecDestroy(&volume_weights);
  MatNullSpaceDestroy(&nullspace);
  MatDestroy(&system);
  MatDestroy(&stiffness);
  MatDestroy(&preconditioner);
}
void Field::clear_load() {
  at_owners = conducted_added = false;
  PS_PETSC(VecSet(load, 0));
  PS_PETSC(VecSet(local_load, 0));
  plasma_load.assign(mesh.cells.size(), {});
}
void Field::add(const Cell &c, const std::array<double, 4> &q, bool volume) {
  PetscScalar *values;
  PS_PETSC(VecGetArray(local_load, &values));
  for (int i = 0; i < 4; ++i) values[c.node[i]] += q[i];
  PS_PETSC(VecRestoreArray(local_load, &values));
  if (volume && c.material == 1)
    for (int i = 0; i < 4; ++i)
      plasma_load.at(c.order - mesh.cell_offsets[mesh.rank])[i] += q[i];
}
// number: of the load of a cell, or nothing for a cell that is left out.
template <class Number> Field::LoadedCells Field::loaded_cells(Number number) const {
  LoadedCells found;
  found.made_for = {mesh.cells.size(), mesh.tagged_cells.size(), mesh.nodes.size()};
  for (std::size_t c = 0; c < mesh.cells.size(); ++c)
    if (const auto load = number(c)) found.cells.push_back({mpi_count(*load), mesh.cells[c].node});
  if (thread_count() == 1) return found;
  found.offset.assign(mesh.nodes.size() + 1, 0);
  for (const auto &cell : found.cells)
    for (int node : cell.node) ++found.offset.at(node + 1);
  std::partial_sum(found.offset.begin(), found.offset.end(), found.offset.begin());
  found.corners.resize(found.offset.back());
  auto next = found.offset;
  for (const auto &cell : found.cells)
    for (int i = 0; i < 4; ++i) found.corners[next[cell.node[i]]++] = {cell.load, i};
  return found;
}
// Each node gets the loads in the order of the cells. One thread can go through the cells themselves, whose loads
// then come one after the other from memory.
template <class Load> void Field::add_loads(const LoadedCells &loaded, Vec local, Load load) const {
  require(loaded.made_for == std::array{mesh.cells.size(), mesh.tagged_cells.size(), mesh.nodes.size()},
          "Refresh the field mesh after changing mesh topology");
  PetscScalar *values;
  PS_PETSC(VecGetArray(local, &values));
  if (loaded.offset.empty())
    for (const auto &cell : loaded.cells) {
      const std::array<double, 4> &q = load(cell.load);
      for (int i = 0; i < 4; ++i) values[cell.node[i]] += q[i];
    }
  else
    parallel_for(mesh.nodes.size(), [&](std::size_t node) {
      double sum = 0;
      for (auto j = loaded.offset[node]; j < loaded.offset[node + 1]; ++j)
        sum += load(loaded.corners[j].load)[loaded.corners[j].corner];
      values[node] += sum;
    });
  PS_PETSC(VecRestoreArray(local, &values));
}
void Field::add_cell_loads() {
  const int cells = mpi_count(mesh.cells.size());
  require(plasma_load.size() == mesh.cells.size() && tagged_load.size() == mesh.tagged_cells.size(),
          "Element load size does not match mesh");
  add_loads(charged_cells, local_load, [&, plasma = plasma_load.data(), tagged = tagged_load.data()](int load)
            -> const std::array<double, 4> & { return load < cells ? plasma[load] : tagged[load - cells]; });
}
void Field::add_local(Vec local, Vec nodal) const {
  // The gather graph includes ghost nodes and maps geometric (not reduced
  // conductor) DOFs. Every rank's partial load must be added at its owner.
  PS_PETSC(VecScatterBegin(scatter, local, nodal, ADD_VALUES, SCATTER_REVERSE));
  PS_PETSC(VecScatterEnd(scatter, local, nodal, ADD_VALUES, SCATTER_REVERSE));
  PS_PETSC(VecSet(local, 0));
}
void Field::add_at_owners(const std::vector<std::array<double, 4>> &loads, Vec nodal) {
  if (all_cells.cells.empty()) all_cells = loaded_cells([](std::size_t c) { return std::optional(c); });
  Vec local;
  PS_PETSC(VecDuplicate(local_load, &local));
  PS_PETSC(VecSet(local, 0));
  add_loads(all_cells, local, [&](int cell) -> const std::array<double, 4> & { return loads[cell]; });
  add_local(local, nodal);
  PS_PETSC(VecDestroy(&local));
}
void Field::assemble_load() {
  const PhaseScope scope(Phase::assemble);
  add_local(local_load, load);
  at_owners = true;
  add_conducted();
}
void Field::add_conducted() {
  if (!conducted || conducted_added) return;
  PS_PETSC(VecAXPY(load, 1., conducted));
  at_owners = conducted_added = true;
}
double Field::conductance(const Cell &c, const V3 &a, const V3 &b) const {
  double sum = options.conductivity[c.material - 2] * c.volume * dot(a, b);
  const double sheet = options.surface_conductivity[c.material - 2];
  if (sheet > 0)
    for (int f = 0; f < 4; ++f)
      if (c.boundary[f] == 30) { // the tangential field is the same on both sides of the face
        const auto n = c.outward(f);
        sum += sheet * c.area(f) * (dot(a, b) - dot(a, n) * dot(b, n));
      }
  return sum;
}
// The charge of a node whose neighbours are held at their potential relaxes by the share
// dt G_ii / (K_ii + dt G_ii) in a step of backward Euler. The charge on a contact leaks like that.
void Field::set_contact_share() {
  std::vector<std::array<double, 4>> loads(mesh.cells.size());
  Vec sums[2]; // dt G_ii and K_ii + dt G_ii
  for (int k = 0; k < 2; ++k) {
    parallel_for(mesh.cells.size(), [&](std::size_t ci) {
      const auto &c = mesh.cells[ci];
      for (int i = 0; i < 4; ++i)
        loads[ci][i] = (c.material > 1 ? options.conduction_step * conductance(c, c.grad[i], c.grad[i]) : 0) +
                       (k ? epsilon(c) * c.volume * dot(c.grad[i], c.grad[i]) : 0);
    });
    PS_PETSC(VecDuplicate(phi, &sums[k]));
    PS_PETSC(VecSet(sums[k], 0));
    add_at_owners(loads, sums[k]);
  }
  PS_PETSC(VecDuplicate(phi, &contact_share));
  PS_PETSC(VecSet(contact_share, 0));
  const PetscScalar *leak, *all;
  PetscScalar *share;
  PS_PETSC(VecGetArrayRead(sums[0], &leak));
  PS_PETSC(VecGetArrayRead(sums[1], &all));
  PS_PETSC(VecGetArray(contact_share, &share));
  for (const auto &sink : sinks) share[sink.first] = leak[sink.first] / all[sink.first];
  PS_PETSC(VecRestoreArray(contact_share, &share));
  PS_PETSC(VecRestoreArrayRead(sums[1], &all));
  PS_PETSC(VecRestoreArrayRead(sums[0], &leak));
  for (auto &sum : sums) PS_PETSC(VecDestroy(&sum));
  refresh_mesh(); // finds the contacts
  if (global_sum(double(contacts.size()), mesh.comm) == 0) PS_PETSC(VecDestroy(&contact_share));
}
std::map<int, double> Field::conduct(std::vector<std::array<std::array<double, 4>, 4>> &surface) {
  std::map<int, double> reached;
  if (!conducted) return reached;
  std::vector<std::array<double, 4>> loads(mesh.cells.size());
  parallel_for(mesh.cells.size(), [&](std::size_t ci) {
    const auto &c = mesh.cells[ci];
    if (c.material == 1) return;
    auto &q = loads[ci];
    for (int i = 1; i < 4; ++i) { // node 0 closes the sum: conduction only moves charge
      q[i] = options.conduction_step * conductance(c, c.grad[i], electric[ci]);
      q[0] -= q[i];
    }
  });
  Vec moved;
  PS_PETSC(VecDuplicate(load, &moved));
  PS_PETSC(VecSet(moved, 0));
  add_at_owners(loads, moved);
  PetscScalar *values;
  PS_PETSC(VecGetArray(moved, &values));
  for (const auto &[node, tag] : sinks) {
    reached[tag] += values[node];
    values[node] = 0;
  }
  PS_PETSC(VecRestoreArray(moved, &values));
  PS_PETSC(VecAXPY(conducted, 1., moved));
  PS_PETSC(VecAXPY(load, 1., moved));
  PS_PETSC(VecDestroy(&moved));
  if (contact_share) {
    PS_PETSC(VecGetArray(local_load, &values));
    for (const auto &at : contacts) {
      double &left = surface.at(at.cell)[at.face][at.corner];
      const double charge = at.share * left;
      left -= charge;
      reached[at.tag] += charge;
      values[mesh.cells[at.cell].node[at.corner]] -= charge;
    }
    PS_PETSC(VecRestoreArray(local_load, &values));
    if (!node_solver) add_local(local_load, load);
  }
  return reached;
}
double Field::conducted_charge() const {
  if (!conducted) return 0;
  const PetscScalar *values;
  PetscInt count;
  PS_PETSC(VecGetLocalSize(conducted, &count));
  PS_PETSC(VecGetArrayRead(conducted, &values));
  const double sum = std::accumulate(values, values + count, 0.);
  PS_PETSC(VecRestoreArrayRead(conducted, &values));
  return sum;
}
void Field::add_shares(std::vector<double> &nodal) const {
  require(nodal.size() == mesh.nodes.size(), "Node values do not match the mesh");
  const PhaseScope scope(Phase::assemble);
  std::vector<int> place(nodal.size()); // by local node: that of its first image among the sums
  std::vector<double> sums;
  std::vector<PetscInt> rows;
  for (std::size_t i = 0; i < nodal.size(); ++i) {
    if (first_image[i] == static_cast<int>(i)) {
      place[i] = mpi_count(rows.size());
      rows.push_back(mesh.nodes[i].gid);
      sums.push_back(0);
    } else place[i] = place[first_image[i]];
    sums[place[i]] += nodal[i];
  }
  if (mesh.size > 1) {
    if (!node_sums) node_sums = std::make_unique<RowExchange>(mesh.comm, mesh.global_nodes);
    if (!node_sums_connected) node_sums->connect(rows, mpi_count(rows.size()));
    node_sums_connected = true;
    node_sums->sum(sums.data());
  }
  for (std::size_t i = 0; i < nodal.size(); ++i) nodal[i] = sums[place[i]];
}
std::vector<double> Field::local_values(Vec nodal) const {
  const PhaseScope scope(Phase::assemble);
  Vec local;
  PS_PETSC(VecDuplicate(local_phi, &local));
  PS_PETSC(VecScatterBegin(scatter, nodal, local, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(scatter, nodal, local, INSERT_VALUES, SCATTER_FORWARD));
  const PetscScalar *data;
  PS_PETSC(VecGetArrayRead(local, &data));
  std::vector<double> result(data, data + mesh.nodes.size());
  PS_PETSC(VecRestoreArrayRead(local, &data));
  PS_PETSC(VecDestroy(&local));
  return result;
}
namespace {
// The options for the multigrid of PETSc are fit for a run on one rank with the same case. groups: how the names of
// options without effect begin. taken: those with one.
void note_idle_options(MPI_Comm comm, const std::vector<std::string> &groups, const std::set<std::string> &taken) {
  std::string idle;
  for (const auto &name : given_options(groups)) {
    if (taken.count(name)) continue;
    idle += ' ' + name;
    // PETSc knows the names of the other groups by now, but reads the last one with its own setup.
    if (name.rfind(groups.back(), 0) == 0) accept_option(name);
  }
  if (!idle.empty())
    PS_PETSC(PetscPrintf(comm, "NOTE: without effect on the built-in Poisson solver of several ranks:%s\n", idle.c_str()));
}
} // namespace
void Field::setup_solver() {
  if (solver_ready) return;
  solver_ready = true;
  PetscBool shared = PETSC_TRUE, cg, gamg;
  PS_PETSC(ps::OptionsGetBool(nullptr, nullptr, "-shared_memory_solver", &shared, nullptr));
  if (exterior) {
    exterior->setup_solver(shared);
    if (exterior->solving_team()) note_idle_options(mesh.comm, {"-exterior_pc_", "-exterior_mg_"}, {"-exterior_pc_type"});
    return;
  }
  const auto points = std::move(solver_points);
  PC pc;
  PS_PETSC(KSPGetPC(ksp, &pc));
  PS_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp), KSPCG, &cg));
  PS_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc), PCGAMG, &gamg));
  if (mesh.size == 1 || !shared || !cg || !gamg || singular) {
    PS_PETSC(KSPSetUp(ksp));
    return;
  }
  std::vector<PetscInt> bodies;
  for (const auto &body : floating_dof) bodies.push_back(body.second);
  node_solver = std::make_unique<NodeSolver>(system, preconditioner ? preconditioner : system, points, bodies);
  connect_solver();
  note_idle_options(mesh.comm, {"-ksp_", "-pc_", "-mg_"},
                    {"-ksp_type", "-pc_type", "-ksp_rtol", "-ksp_atol", "-ksp_max_it", "-ksp_initial_guess_nonzero"});
}
std::string Field::solver_name() const {
  const auto *team = exterior ? exterior->solving_team() : node_solver.get();
  if (!team) return "petsc";
  std::string name = "shared_memory ranks=" + std::to_string(team->ranks()) + " rows=";
  for (std::size_t i = 0; i < team->sizes().size(); ++i)
    name += (i ? "," : "") + std::to_string(team->sizes()[i]);
  return name + (team->single_precision() ? " preconditioner=single" : " preconditioner=double");
}
void Field::connect_solver() {
  std::vector<PetscInt> rows;
  std::unordered_map<PetscInt, int> place;
  const auto at = [&](PetscInt row) {
    const auto [entry, added] = place.emplace(row, mpi_count(rows.size()));
    if (added) rows.push_back(row);
    return entry->second;
  };
  local_values_at.clear();
  owned_values_at.clear();
  row_values_at.clear();
  // First those of the cells: they get charge in every step.
  for (const auto &cell : mesh.cells)
    for (const auto gid : cell.gid) at(dof(gid));
  const int often = mpi_count(rows.size());
  for (const auto &node : mesh.nodes) local_values_at.push_back(at(dof(node.gid)));
  for (const auto &node : mesh.field_nodes) owned_values_at.push_back(at(dof(node.gid)));
  PetscInt first, last;
  PS_PETSC(VecGetOwnershipRange(algebra_phi, &first, &last));
  for (auto row = first; row < last; ++row) row_values_at.push_back(at(row));
  shares.resize(rows.size());
  values.resize(rows.size());
  node_solver->connect(rows, often);
}
// Every rank gives its shares of the charge to the ranks that solve, and gets the potential of its nodes from them.
void Field::solve_by_team() {
  add_conducted();
  // By the rows that this rank owns; the shares of the others are zero.
  const auto of_owner = [&](auto &&value) {
    std::vector<double> given(values.size());
    for (std::size_t i = 0; i < row_values_at.size(); ++i) given[row_values_at[i]] = value(i);
    return given;
  };
  if (constant_changed) {
    const PetscScalar *given, *lifted, *external = nullptr;
    PetscInt first;
    PS_PETSC(VecGetOwnershipRange(rhs, &first, nullptr));
    PS_PETSC(VecGetArrayRead(boundary_values, &given));
    PS_PETSC(VecGetArrayRead(lift, &lifted));
    if (external_load) PS_PETSC(VecGetArrayRead(external_load, &external));
    std::vector<char> is_fixed(row_values_at.size());
    for (const auto row : fixed) is_fixed[row - first] = 1;
    const auto constant = [&](std::size_t i) {
      return (is_fixed[i] ? given[i] : -lifted[i]) + (external ? external[i] : 0);
    };
    node_solver->set_constant(of_owner(constant), of_owner([&](std::size_t i) { return is_fixed[i]; }));
    if (external_load) PS_PETSC(VecRestoreArrayRead(external_load, &external));
    PS_PETSC(VecRestoreArrayRead(lift, &lifted));
    PS_PETSC(VecRestoreArrayRead(boundary_values, &given));
    constant_changed = false;
  }
  PetscReal relative, absolute;
  PetscInt most;
  PetscBool guess;
  PS_PETSC(KSPGetTolerances(ksp, &relative, &absolute, nullptr, &most));
  PS_PETSC(KSPGetInitialGuessNonzero(ksp, &guess));
  if (!guess || start_changed) {
    const PetscScalar *start;
    PS_PETSC(VecGetArrayRead(algebra_phi, &start));
    node_solver->set_start(of_owner([&](std::size_t i) { return guess ? start[i] : 0.; }));
    PS_PETSC(VecRestoreArrayRead(algebra_phi, &start));
    start_changed = false;
  }
  std::fill(shares.begin(), shares.end(), 0.);
  const PetscScalar *charge;
  PS_PETSC(VecGetArrayRead(local_load, &charge));
  for (std::size_t i = 0; i < local_values_at.size(); ++i) shares[local_values_at[i]] += charge[i];
  PS_PETSC(VecRestoreArrayRead(local_load, &charge));
  if (at_owners) {
    PS_PETSC(VecGetArrayRead(load, &charge));
    for (std::size_t i = 0; i < owned_values_at.size(); ++i) shares[owned_values_at[i]] += charge[i];
    PS_PETSC(VecRestoreArrayRead(load, &charge));
  }
  std::vector<double> charges, potentials;
  for (const auto &body : floating_dof) charges.push_back(floating_charge.at(body.first));
  const auto report = node_solver->solve(shares, at_owners, charges, {relative, absolute, static_cast<int>(most)}, values,
                                         potentials);
  iterations = report.iterations;
  relative_residual = report.residual / std::max(report.load, 1e-30);
  require(is_finite(report.residual) && is_finite(report.load) && is_finite(relative_residual), "Nonfinite Poisson residual");
  auto next = potentials.begin();
  for (const auto &body : floating_dof) floating_potential[body.first] = *next++;
  for (std::size_t i = 0; i < potential.size(); ++i) potential[i] = values[local_values_at[i]];
  const auto keep = [&](Vec nodal, const std::vector<int> &at) {
    PetscScalar *to;
    PS_PETSC(VecGetArray(nodal, &to));
    for (std::size_t i = 0; i < at.size(); ++i) to[i] = values[at[i]];
    PS_PETSC(VecRestoreArray(nodal, &to));
  };
  keep(algebra_phi, row_values_at);
  if (prolongation) keep(phi, owned_values_at);
}
void Field::solve() {
  setup_solver();
  const PhaseScope scope(Phase::poisson);
  if (node_solver) {
    neutralizing_charge = 0;
    solve_by_team();
    find_electric();
    return;
  }
  assemble_load();
  if (prolongation) {
    PS_PETSC(MatMultTranspose(prolongation, load, rhs));
    PS_PETSC(VecAXPY(rhs, -1., lift));
  } else PS_PETSC(VecWAXPY(rhs, -1., lift, load));
  // Every rank sets rows of its own. The assembly of a vector would let all ranks wait for each other.
  PetscInt first, last;
  PetscScalar *values;
  const PetscScalar *given;
  PS_PETSC(VecGetOwnershipRange(rhs, &first, &last));
  PS_PETSC(VecGetArray(rhs, &values));
  PS_PETSC(VecGetArrayRead(boundary_values, &given));
  for (const auto &body : floating_dof)
    if (body.second >= first && body.second < last) values[body.second - first] += floating_charge.at(body.first);
  for (const auto row : fixed) values[row - first] = given[row - first];
  PS_PETSC(VecRestoreArrayRead(boundary_values, &given));
  PS_PETSC(VecRestoreArray(rhs, &values));
  if (external_load) PS_PETSC(VecAXPY(rhs, 1., external_load));
  if (exterior) {
    exterior->solve(iterations, relative_residual);
    if (prolongation) PS_PETSC(MatMult(prolongation, algebra_phi, phi));
    gather();
    return;
  }
  neutralizing_charge = 0;
  if (singular) {
    PetscScalar q, volume;
    PetscReal magnitude;
    PS_PETSC(VecSum(rhs, &q));
    PS_PETSC(VecNorm(rhs, NORM_1, &magnitude));
    if (options.neutralizing_background) {
      PS_PETSC(VecSum(volume_weights, &volume));
      neutralizing_charge = -q;
      PS_PETSC(VecAXPY(rhs, -q / volume, volume_weights));
    } else
      require(std::abs(q) < 1e-11 * std::max(1., magnitude),
              "Periodic/pure Neumann Poisson requires net zero charge; explicitly enable "
              "-neutralizing_background to add uniform compensating charge");
    PS_PETSC(MatNullSpaceRemove(nullspace, rhs));
  }
  double nr, nb;
  PS_PETSC(KSPSolve(ksp, rhs, algebra_phi));
  if (singular)
    PS_PETSC(MatNullSpaceRemove(nullspace, algebra_phi));
  PS_PETSC(KSPGetIterationNumber(ksp, &iterations));
  Vec residual;
  PS_PETSC(VecDuplicate(rhs, &residual));
  PS_PETSC(MatMult(system, algebra_phi, residual));
  PS_PETSC(VecAXPY(residual, -1., rhs));
  PS_PETSC(VecNorm(residual, NORM_2, &nr));
  PS_PETSC(VecNorm(rhs, NORM_2, &nb));
  PS_PETSC(VecDestroy(&residual));
  relative_residual = nr / std::max(nb, 1e-30);
  require(is_finite(nr) && is_finite(nb) && is_finite(relative_residual),
          "Nonfinite Poisson residual");
  if (prolongation) PS_PETSC(MatMult(prolongation, algebra_phi, phi));
  gather();
}
void Field::restore_potential() {
  start_changed = true;
  if (!prolongation) return;
  PS_PETSC(MatMultTranspose(prolongation, phi, algebra_phi));
  PS_PETSC(VecPointwiseDivide(algebra_phi, algebra_phi, multiplicity));
  // The mean over the nodes of a body differs from their common value in the last bit.
  std::set<int> done;
  PetscInt first, last;
  PS_PETSC(VecGetOwnershipRange(phi, &first, &last));
  for (const auto &node : floating_node_tags) {
    if (!done.insert(node.second).second || node.first < first || node.first >= last) continue;
    PetscScalar value;
    PS_PETSC(VecGetValues(phi, 1, &node.first, &value));
    PS_PETSC(VecSetValue(algebra_phi, floating_dof.at(node.second), value, INSERT_VALUES));
  }
  PS_PETSC(VecAssemblyBegin(algebra_phi));
  PS_PETSC(VecAssemblyEnd(algebra_phi));
  Vec expanded;
  PS_PETSC(VecDuplicate(phi, &expanded));
  PS_PETSC(MatMult(prolongation, algebra_phi, expanded));
  PS_PETSC(VecAXPY(expanded, -1., phi));
  PetscReal error, scale;
  PS_PETSC(VecNorm(expanded, NORM_INFINITY, &error));
  PS_PETSC(VecNorm(phi, NORM_INFINITY, &scale));
  PS_PETSC(VecDestroy(&expanded));
  require(is_finite(error) && error <= 1e-11 * std::max(1., scale),
          "Checkpoint floating surface is not equipotential");
}
void Field::gather() {
  auto &clock = phase_clock();
  const auto caller = clock.enter(Phase::poisson);
  PS_PETSC(VecScatterBegin(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  PS_PETSC(VecScatterEnd(scatter, phi, local_phi, INSERT_VALUES, SCATTER_FORWARD));
  const PetscScalar *a;
  PS_PETSC(VecGetArrayRead(local_phi, &a));
  std::copy(a, a + potential.size(), potential.begin());
  PS_PETSC(VecRestoreArrayRead(local_phi, &a));
  if (!floating_dof.empty()) {
    PetscInt first, last;
    PS_PETSC(VecGetOwnershipRange(algebra_phi, &first, &last));
    std::vector<double> values;
    for (const auto &body : floating_dof) {
      values.push_back(0);
      if (body.second >= first && body.second < last)
        PS_PETSC(VecGetValues(algebra_phi, 1, &body.second, &values.back()));
    }
    MPI_Allreduce(MPI_IN_PLACE, values.data(), mpi_count(values.size()), MPI_DOUBLE, MPI_SUM, mesh.comm);
    auto next = values.begin();
    for (const auto &body : floating_dof) floating_potential[body.first] = *next++;
  }
  clock.enter(caller);
  find_electric();
}
void Field::find_electric() {
  const PhaseScope scope(Phase::gather);
  parallel_for(mesh.cells.size(), [&](std::size_t c) {
    electric[c] = external_field;
    const auto &cell = gradient_cells[c];
    for (int i = 0; i < 4; ++i)
      electric[c] = electric[c] - potential[cell.node[i]] * cell.grad[i];
  });
}
double Field::energy_share() const {
  double u = 0;
  for (std::size_t i = 0; i < energy_weights.size(); ++i) u += energy_weights[i] * dot(electric[i], electric[i]);
  return u;
}
double Field::exterior_energy() const {
  const PhaseScope scope(Phase::poisson);
  return exterior ? exterior->energy(algebra_phi) : 0;
}
double Field::energy() const { return global_sum(energy_share(), mesh.comm) + exterior_energy(); }
double Field::load_share() const {
  double q = conducted_added ? 0 : conducted_charge();
  for (Vec part : {load, local_load}) {
    const PetscScalar *values;
    PetscInt count;
    PS_PETSC(VecGetLocalSize(part, &count));
    PS_PETSC(VecGetArrayRead(part, &values));
    q += std::accumulate(values, values + count, 0.);
    PS_PETSC(VecRestoreArrayRead(part, &values));
  }
  if (mesh.rank == 0) // every rank knows the charge of the bodies
    for (const auto &body : floating_charge) q += body.second;
  return q;
}
double Field::load_sum() const { return global_sum(load_share(), mesh.comm); }
} // namespace ps
