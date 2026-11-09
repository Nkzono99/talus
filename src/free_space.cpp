#include "plasmasim/distributed.hpp"
#include "plasmasim/mesh.hpp"
#include <algorithm>
#include <numeric>

namespace ps {
namespace {
struct Facet {
  std::array<PetscInt, 3> vertex;
  std::array<V3, 3> x;
  V3 normal;
  int tag;
};
std::vector<bool> outer_shells(const std::vector<Facet> &faces) {
  std::vector<std::size_t> parent(faces.size());
  std::iota(parent.begin(), parent.end(), 0);
  const auto root = [&](std::size_t i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  std::map<std::array<PetscInt, 2>, std::vector<std::size_t>> edges;
  for (std::size_t i = 0; i < faces.size(); ++i)
    for (int j = 0; j < 3; ++j) {
      std::array<PetscInt, 2> edge{faces[i].vertex[j], faces[i].vertex[(j + 1) % 3]};
      std::sort(edge.begin(), edge.end());
      edges[edge].push_back(i);
    }
  for (const auto &edge : edges) {
    require(edge.second.size() == 2, "Free-space boundary must consist of closed manifold shells");
    parent[root(edge.second[1])] = root(edge.second[0]);
  }
  std::vector<double> volume(faces.size());
  for (std::size_t i = 0; i < faces.size(); ++i) {
    const auto &f = faces[i];
    const auto r = root(i);
    const auto area = cross(f.x[1] - f.x[0], f.x[2] - f.x[0]);
    const double orientation = dot(area, f.normal) > 0 ? 1 : -1;
    // A component-local reference avoids cancellation on translated meshes.
    volume[r] += orientation * dot(f.x[0] - faces[r].x[0], area) / 6;
  }
  std::vector<bool> result(faces.size());
  for (std::size_t i = 0; i < faces.size(); ++i) {
    require(is_finite(volume[root(i)]) && volume[root(i)] != 0,
            "Free-space boundary shell has zero or nonfinite signed volume");
    result[i] = volume[root(i)] > 0;
  }
  return result;
}
Facet facet(const Cell &c, int face) {
  Facet f{};
  int j = 0;
  for (int i = 0; i < 4; ++i)
    if (i != face) {
      f.vertex[j] = c.vertex[i];
      f.x[j++] = c.x[i];
    }
  f.normal = c.outward(face);
  f.tag = c.boundary[face];
  return f;
}
} // namespace
void mark_free_space_boundary(RawMesh &mesh) {
  using Key = std::array<PetscInt, 3>;
  std::map<Key, std::pair<Facet, int>> directory;
  for (const auto &raw : mesh.cells) {
    Cell c;
    c.vertex = raw.v;
    for (int i = 0; i < 4; ++i)
      c.x[i] = mesh.points.at(raw.v[i]);
    c.geometry();
    for (int face = 0; face < 4; ++face) {
      const auto f = facet(c, face);
      auto key = f.vertex;
      std::sort(key.begin(), key.end());
      auto &entry = directory[key];
      entry.first = f;
      ++entry.second;
    }
  }
  std::vector<Facet> faces;
  std::vector<Key> keys;
  for (const auto &entry : directory)
    if (entry.second.second == 1) {
      faces.push_back(entry.second.first);
      keys.push_back(entry.first);
    }
  const auto outer = outer_shells(faces);
  for (std::size_t i = 0; i < faces.size(); ++i)
    if (outer[i])
      mesh.faces[keys[i]] = 50;
}
void mark_free_space_boundary(Mesh &mesh) {
  for (int flag : mesh.options.periodic)
    require(!flag, "Free-space Green function cannot be combined with periodic directions");
  std::vector<Facet> local;
  for (const auto &c : mesh.cells)
    for (int face = 0; face < 4; ++face)
      if (c.neighbor_rank[face] < 0)
        local.push_back(facet(c, face));
  const int count = mpi_count(local.size());
  std::vector<int> counts(mesh.size), offsets(mesh.size);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, mesh.comm);
  std::size_t total = 0;
  for (int r = 0; r < mesh.size; ++r) {
    offsets[r] = mpi_count(total);
    total += counts[r];
  }
  mpi_count(total);
  // Mesh reuse needs only the boundary topology, not the volume mesh.
  std::vector<Facet> faces(total);
  const MpiRecord<Facet> record;
  MPI_Allgatherv(local.data(), count, record, faces.data(), counts.data(), offsets.data(),
                 record, mesh.comm);
  const auto outer = outer_shells(faces);
  std::map<PetscInt, int> conductor;
  for (std::size_t i = 0; i < faces.size(); ++i)
    if (!outer[i] && (faces[i].tag == 10 || faces[i].tag == 11))
      for (auto v : faces[i].vertex) {
        require(!conductor.count(v) || conductor[v] == faces[i].tag,
                "Conflicting conductor tags on a vertex");
        conductor[v] = faces[i].tag;
      }
  std::size_t i = offsets[mesh.rank];
  for (auto &c : mesh.cells) {
    for (int face = 0; face < 4; ++face)
      if (c.neighbor_rank[face] < 0 && outer[i++])
        c.boundary[face] = 50;
    for (int j = 0; j < 4; ++j)
      c.node_boundary[j] = conductor.count(c.vertex[j]) ? conductor.at(c.vertex[j]) : 0;
  }
  for (auto &node : mesh.field_nodes)
    node.boundary = conductor.count(node.vertex) ? conductor.at(node.vertex) : 0;
  mesh.refresh_local_nodes();
}
} // namespace ps
