#include "talus/distributed.hpp"
#include "talus/mesh.hpp"
#include "talus/parallel.hpp"
#include <algorithm>
#include <map>
#include <numeric>
#include <tuple>

namespace ps {
namespace {
struct SortKey {
  std::uint64_t key = 0;
  PetscInt id = 0;
  bool operator<(const SortKey &b) const { return std::tie(key, id) < std::tie(b.key, b.id); }
};
SortKey key(const Cell &cell) {
  std::uint64_t code = 0;
  const auto center = cell.center();
  for (int d = 0; d < 3; ++d) {
    const auto value = static_cast<std::uint64_t>(std::clamp(center[d], 0., 1.) * ((1u << 21) - 1));
    for (int bit = 0; bit < 21; ++bit)
      code |= ((value >> bit) & 1) << (3 * bit + d);
  }
  return {code, cell.id};
}
void morton_partition(Mesh &m) {
  const auto less = [](const Cell &a, const Cell &b) { return key(a) < key(b); };
  std::sort(m.cells.begin(), m.cells.end(), less);
  // At most 32 samples per rank keeps replicated sampling metadata O(P),
  // unlike P samples per rank. A second exchange gives exact equal cell counts.
  const int n = static_cast<int>(std::min<std::size_t>(32, m.cells.size()));
  std::vector<SortKey> sample;
  for (int i = 0; i < n; ++i)
    sample.push_back(key(m.cells[(2 * i + 1) * m.cells.size() / (2 * n)]));
  std::vector<int> counts(m.size), displacements(m.size);
  const int count_samples = mpi_count(sample.size());
  MPI_Allgather(&count_samples, 1, MPI_INT, counts.data(), 1, MPI_INT, m.comm);
  std::size_t total = 0;
  for (int r = 0; r < m.size; ++r) {
    displacements[r] = mpi_count(total);
    total += counts[r];
  }
  mpi_count(total);
  std::vector<SortKey> samples(total);
  const MpiRecord<SortKey> record;
  MPI_Allgatherv(sample.data(), count_samples, record, samples.data(), counts.data(),
                 displacements.data(), record, m.comm);
  std::sort(samples.begin(), samples.end());
  std::vector<SortKey> splitters;
  for (int r = 1; r < m.size; ++r)
    splitters.push_back(samples[r * samples.size() / m.size]);
  std::vector<std::vector<Cell>> outgoing(m.size);
  for (const auto &cell : m.cells)
    outgoing[std::upper_bound(splitters.begin(), splitters.end(), key(cell)) - splitters.begin()]
        .push_back(cell);
  std::vector<Cell>().swap(m.cells);
  m.cells = exchange_records(std::move(outgoing), m.comm);
  std::sort(m.cells.begin(), m.cells.end(), less);
  PetscInt count = static_cast<PetscInt>(m.cells.size()), first = 0;
  MPI_Exscan(&count, &first, 1, MPIU_INT, MPI_SUM, m.comm);
  if (m.rank == 0)
    first = 0;
  m.cell_offsets.resize(m.size + 1);
  for (int r = 0; r <= m.size; ++r)
    m.cell_offsets[r] = (static_cast<long long>(r) * m.global_cells + m.size - 1) / m.size;
  outgoing.resize(m.size);
  for (std::size_t i = 0; i < m.cells.size(); ++i) {
    auto &cell = m.cells[i];
    cell.order = first + static_cast<PetscInt>(i);
    const int owner = std::upper_bound(m.cell_offsets.begin(), m.cell_offsets.end(), cell.order) -
                      m.cell_offsets.begin() - 1;
    outgoing[owner].push_back(cell);
  }
  std::vector<Cell>().swap(m.cells);
  m.cells = exchange_records(std::move(outgoing), m.comm);
  std::sort(m.cells.begin(), m.cells.end(),
            [](const Cell &a, const Cell &b) { return a.order < b.order; });
  require(m.cells.size() ==
              static_cast<std::size_t>(m.cell_offsets[m.rank + 1] - m.cell_offsets[m.rank]),
          "Distributed cell partition mismatch");
}
using Face = std::array<PetscInt, 3>;
struct FaceRequest {
  Face key;
  int rank, cell, face, material, tag;
  PetscInt order;
  V3 shift;
};
struct FaceReply {
  int cell, face, rank, neighbor, boundary;
  PetscInt order;
  V3 shift;
};
std::uint64_t mix(std::uint64_t x) {
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
std::array<int, 3> logical(PetscInt vertex, int n) {
  return {vertex % (n + 1), (vertex / (n + 1)) % (n + 1), vertex / ((n + 1) * (n + 1))};
}
PetscInt vertex(const std::array<int, 3> &x, int n) {
  return (x[2] * (n + 1) + x[1]) * (n + 1) + x[0];
}
void connect_faces(Mesh &m, int n, bool free_space) {
  std::vector<std::vector<FaceRequest>> requests(m.size);
  for (std::size_t ci = 0; ci < m.cells.size(); ++ci)
    for (int face = 0; face < 4; ++face) {
      const auto &c = m.cells[ci];
      FaceRequest r{};
      r.rank = m.rank;
      r.cell = ci;
      r.face = face;
      r.material = c.material;
      r.order = c.order;
      int j = 0;
      for (int i = 0; i < 4; ++i)
        if (i != face)
          r.key[j++] = c.vertex[i];
      for (int d = 0; d < 3; ++d)
        for (int side = 0; side < 2; ++side) {
          bool plane = true;
          for (auto v : r.key)
            plane = plane && logical(v, n)[d] == side * n;
          if (!plane)
            continue;
          if (m.options.periodic[d]) {
            r.tag = 40;
            r.shift[d] = side ? -1 : 1;
            if (side)
              for (auto &v : r.key) {
                auto x = logical(v, n);
                x[d] = 0;
                v = vertex(x, n);
              }
          } else
            r.tag = free_space ? 50 : d == 2 ? 10 + side : 20;
        }
      std::sort(r.key.begin(), r.key.end());
      const auto hash = mix(r.key[0]) ^ mix(r.key[1] + 0x9e3779b97f4a7c15ULL) ^
                        mix(r.key[2] + 0xd1342543de82ef95ULL);
      requests[hash % m.size].push_back(r);
    }
  auto faces = exchange_records(std::move(requests), m.comm);
  std::sort(faces.begin(), faces.end(),
            [](const FaceRequest &a, const FaceRequest &b) { return a.key < b.key; });
  std::vector<std::vector<FaceReply>> replies(m.size);
  for (std::size_t first = 0; first < faces.size();) {
    auto last = first + 1;
    while (last < faces.size() && faces[last].key == faces[first].key)
      ++last;
    require(last - first <= 2, "Non-manifold distributed face");
    for (auto i = first; i < last; ++i) {
      const auto &r = faces[i];
      FaceReply response{r.cell, r.face, -1, -1, r.tag, -1, r.shift};
      if (last - first == 1)
        require(r.tag > 0 && r.tag != 40, "Unmatched distributed/periodic face");
      else {
        const auto &other = faces[first + (i == first ? 1 : 0)];
        const bool periodic = r.tag == 40;
        require(!periodic || (other.tag == 40 && r.material == other.material),
                "Periodic faces have different materials");
        response.rank = other.rank;
        response.neighbor = other.cell;
        response.order = other.order;
        response.boundary = periodic ? 40 : plasma_interface(r.material, other.material) ? 30 : 0;
      }
      replies[r.rank].push_back(response);
    }
    first = last;
  }
  std::vector<FaceRequest>().swap(faces);
  const auto connected = exchange_records(std::move(replies), m.comm);
  require(connected.size() == 4 * m.cells.size(), "Incomplete distributed adjacency");
  for (const auto &r : connected) {
    auto &c = m.cells.at(r.cell);
    c.neighbor_rank[r.face] = r.rank;
    c.neighbor_cell[r.face] = r.neighbor;
    c.neighbor_order[r.face] = r.order;
    c.boundary[r.face] = r.boundary;
    c.neighbor_shift[r.face] = r.shift;
  }
}
struct NodeRequest {
  PetscInt key;
  int rank;
  Node node;
};
struct NodeReply {
  PetscInt key, gid;
};
void own_nodes(Mesh &m) {
  std::map<PetscInt, Node> referenced;
  for (const auto &c : m.cells)
    for (int i = 0; i < 4; ++i) {
      const Node node{c.gid[i], c.x[i], c.node_boundary[i], c.vertex[i]};
      auto found = referenced.find(c.gid[i]);
      if (found == referenced.end())
        referenced.emplace(c.gid[i], node);
      else if (node.vertex < found->second.vertex)
        found->second = node;
    }
  std::vector<std::vector<NodeRequest>> requests(m.size);
  for (const auto &entry : referenced)
    requests[mix(entry.first) % m.size].push_back({entry.first, m.rank, entry.second});
  referenced.clear();
  auto directory = exchange_records(std::move(requests), m.comm);
  std::sort(directory.begin(), directory.end(), [](const NodeRequest &a, const NodeRequest &b) {
    return std::tie(a.key, a.rank) < std::tie(b.key, b.rank);
  });
  requests.resize(m.size);
  for (std::size_t i = 0; i < directory.size();) {
    auto j = i + 1;
    while (j < directory.size() && directory[j].key == directory[i].key)
      ++j;
    requests[directory[i].rank].push_back(directory[i]);
    i = j;
  }
  auto owned = exchange_records(std::move(requests), m.comm);
  std::sort(owned.begin(), owned.end(),
            [](const NodeRequest &a, const NodeRequest &b) { return a.key < b.key; });
  m.owned_nodes = static_cast<PetscInt>(owned.size());
  PetscInt first = 0, total = 0;
  MPI_Exscan(&m.owned_nodes, &first, 1, MPIU_INT, MPI_SUM, m.comm);
  if (m.rank == 0)
    first = 0;
  MPI_Allreduce(&m.owned_nodes, &total, 1, MPIU_INT, MPI_SUM, m.comm);
  require(total == m.global_nodes, "Distributed node equivalence mismatch");
  std::vector<std::vector<NodeReply>> mappings(m.size);
  for (std::size_t i = 0; i < owned.size(); ++i) {
    auto node = owned[i].node;
    node.gid = first + static_cast<PetscInt>(i);
    m.field_nodes.push_back(node);
    mappings[mix(owned[i].key) % m.size].push_back({owned[i].key, node.gid});
  }
  std::vector<NodeRequest>().swap(owned);
  auto mapped = exchange_records(std::move(mappings), m.comm);
  std::unordered_map<PetscInt, PetscInt> gids;
  for (const auto &r : mapped)
    gids.emplace(r.key, r.gid);
  mappings.resize(m.size);
  for (const auto &r : directory)
    mappings[r.rank].push_back({r.key, gids.at(r.key)});
  std::vector<NodeRequest>().swap(directory);
  gids.clear();
  mapped = exchange_records(std::move(mappings), m.comm);
  for (const auto &r : mapped)
    gids.emplace(r.key, r.gid);
  for (auto &c : m.cells)
    for (auto &gid : c.gid)
      gid = gids.at(gid);
  m.refresh_local_nodes();
}
} // namespace
Mesh distribute_slab(int n, double amplitude, double grading, bool dielectric, MPI_Comm comm,
                     MeshOptions options, bool free_space) {
  require(n >= 2 && n % 2 == 0 && n <= 512, "-n must be even and in [2,512]");
  require(is_finite(amplitude) && std::abs(amplitude) < .25 && is_finite(grading) &&
              grading >= 1 && grading <= 4,
          "Invalid generated mesh shape");
  Mesh m;
  m.comm = comm;
  m.options = options;
  MPI_Comm_rank(comm, &m.rank);
  MPI_Comm_size(comm, &m.size);
  for (int value : options.periodic)
    require(value == 0 || value == 1, "Periodic flags must be 0 or 1");
  const long long nc = 6LL * n * n * n;
  require(nc <= std::numeric_limits<PetscInt>::max() && nc >= m.size,
          "Generated mesh exceeds index range or has fewer cells than ranks");
  m.global_cells = static_cast<PetscInt>(nc);
  m.global_vertices = (n + 1) * (n + 1) * (n + 1);
  std::array<int, 3> dimensions;
  for (int d = 0; d < 3; ++d)
    dimensions[d] = options.periodic[d] ? n : n + 1;
  m.global_nodes = dimensions[0] * dimensions[1] * dimensions[2];
  m.lower = {0, 0, 0};
  m.upper = {1, 1, 1};
  const PetscInt first = nc * m.rank / m.size, last = nc * (m.rank + 1) / m.size;
  m.cells.resize(last - first);
  constexpr int permutations[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                                      {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  parallel_for(m.cells.size(), [&](std::size_t ci) {
    auto &c = m.cells[ci];
    c.id = first + static_cast<PetscInt>(ci);
    const int cube = c.id / 6;
    std::array<int, 3> x{cube % n, (cube / n) % n, cube / (n * n)};
    c.material = dielectric && x[2] < n / 2 ? 2 : 1;
    for (int i = 0; i < 4; ++i) {
      c.vertex[i] = vertex(x, n);
      auto periodic = x;
      for (int d = 0; d < 3; ++d)
        if (options.periodic[d] && periodic[d] == n)
          periodic[d] = 0;
      c.gid[i] = (periodic[2] * dimensions[1] + periodic[1]) * dimensions[0] + periodic[0];
      c.x[i] = detail::slab_point(x[0], x[1], x[2], n, amplitude, grading, dielectric);
      c.node_boundary[i] = !free_space && !options.periodic[2] ? (x[2] == 0   ? 10
                                                                  : x[2] == n ? 11
                                                                              : 0)
                                                               : 0;
      if (i < 3)
        ++x[permutations[c.id % 6][i]];
    }
    c.geometry();
  });
  morton_partition(m);
  connect_faces(m, n, free_space);
  own_nodes(m);
  double h = std::numeric_limits<double>::max();
  for (const auto &c : m.cells)
    for (const auto &g : c.grad)
      h = std::min(h, 1 / norm(g));
  MPI_Allreduce(&h, &m.hmin, 1, MPI_DOUBLE, MPI_MIN, comm);
  return m;
}
} // namespace ps
