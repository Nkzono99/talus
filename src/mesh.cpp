#include "talus/mesh.hpp"
#include "talus/distributed.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <set>
#include <sstream>
#include <type_traits>
#include <unordered_map>

namespace ps {
namespace {
using Face = std::array<PetscInt, 3>;
Face face_key(const RawCell &c, int opposite) {
  Face f{};
  int j = 0;
  for (int i = 0; i < 4; ++i)
    if (i != opposite)
      f[j++] = c.v[i];
  std::sort(f.begin(), f.end());
  return f;
}
std::uint64_t morton(const V3 &p, const V3 &lo, const V3 &hi) {
  std::uint64_t key = 0;
  for (int d = 0; d < 3; ++d) {
    auto v = static_cast<std::uint64_t>(std::clamp((p[d] - lo[d]) / (hi[d] - lo[d]), 0., 1.) *
                                        ((1u << 21) - 1));
    for (int bit = 0; bit < 21; ++bit)
      key |= ((v >> bit) & 1) << (3 * bit + d);
  }
  return key;
}
} // namespace
void Cell::geometry() {
  const V3 a = x[1] - x[0], b = x[2] - x[0], c = x[3] - x[0];
  const double det = dot(a, cross(b, c));
  const double scale = std::max({norm(a), norm(b), norm(c)});
  require(is_finite(det) && scale > 0 && std::abs(det) > 1e-12 * scale * scale * scale,
          "Degenerate or extremely ill-conditioned tetrahedron " + std::to_string(id));
  volume = std::abs(det) / 6;
  grad[1] = (1 / det) * cross(b, c);
  grad[2] = (1 / det) * cross(c, a);
  grad[3] = (1 / det) * cross(a, b);
  grad[0] = -1. * (grad[1] + grad[2] + grad[3]);
  double gradient_norm = 1;
  for (const auto &g : grad)
    gradient_norm = std::max(gradient_norm, std::abs(g[0]) + std::abs(g[1]) + std::abs(g[2]));
  walk_error_scale = 64 * std::numeric_limits<double>::epsilon() * gradient_norm;
}
V3 Cell::center() const {
  return .25 * (x[0] + x[1] + x[2] + x[3]);
}
RawMesh make_slab(int n, double amplitude, double grading, bool dielectric) {
  require(n >= 2 && n % 2 == 0 && n <= 512, "-n must be even and in [2,512]");
  mpi_count(6 * static_cast<std::size_t>(n) * n * n);
  require(is_finite(amplitude) && std::abs(amplitude) < .25,
          "surface amplitude must have magnitude < 0.25");
  require(is_finite(grading) && grading >= 1 && grading <= 4, "grading must be in [1,4]");
  RawMesh m;
  const auto index = [n](int i, int j, int k) -> PetscInt {
    return (static_cast<PetscInt>(k) * (n + 1) + j) * (n + 1) + i;
  };
  for (int k = 0; k <= n; ++k)
    for (int j = 0; j <= n; ++j)
      for (int i = 0; i <= n; ++i) {
        m.points.push_back(detail::slab_point(i, j, k, n, amplitude, grading, dielectric));
      }
  for (int k = 0; k < n; ++k)
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) {
        std::array<int, 3> perm = {0, 1, 2};
        do {
          std::array<int, 3> v = {i, j, k};
          RawCell c;
          c.material = dielectric && k < n / 2 ? 2 : 1;
          c.v[0] = index(v[0], v[1], v[2]);
          for (int a = 0; a < 3; ++a) {
            ++v[perm[a]];
            c.v[a + 1] = index(v[0], v[1], v[2]);
          }
          m.cells.push_back(c);
        } while (std::next_permutation(perm.begin(), perm.end()));
      }
  for (const auto &c : m.cells)
    for (int f = 0; f < 4; ++f) {
      const Face key = face_key(c, f);
      for (int d = 0; d < 3; ++d)
        for (int side = 0; side < 2; ++side) {
          bool match = true;
          for (auto v : key)
            match = match && std::abs(m.points[v][d] - side) < 1e-14;
          if (match)
            m.faces[key] = d == 2 ? 10 + side : 20;
        }
      bool match = dielectric;
      for (auto v : key)
        match = match && v / ((n + 1) * (n + 1)) == n / 2;
      if (match)
        m.faces[key] = 30;
    }
  return m;
}

RawMesh read_gmsh(const std::string &path) {
  std::ifstream in(path);
  require(bool(in), "Cannot open mesh: " + path);
  RawMesh m;
  std::unordered_map<long long, PetscInt> ids;
  std::set<long long> element_ids;
  std::string line;
  bool format = false, nodes = false, elements = false;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    if (line == "$MeshFormat") {
      std::getline(in, line);
      std::istringstream s(line);
      double version = 0;
      int binary = -1, bytes = 0;
      s >> version >> binary >> bytes;
      require(bool(s) && version == 2.2 && binary == 0 && bytes == 8 && !format,
              "Only Gmsh 2.2 ASCII is supported");
      std::getline(in, line);
      if (!line.empty() && line.back() == '\r')
        line.pop_back();
      require(line == "$EndMeshFormat", "Missing EndMeshFormat");
      format = true;
    } else if (line == "$Nodes") {
      require(format && !nodes, "Invalid or repeated Nodes section");
      nodes = true;
      std::getline(in, line);
      long long count = std::stoll(line);
      require(count > 0 && count <= std::numeric_limits<PetscInt>::max(), "Invalid node count");
      for (long long i = 0; i < count; ++i) {
        std::getline(in, line);
        std::istringstream s(line);
        long long id;
        V3 p{};
        s >> id >> p[0] >> p[1] >> p[2];
        require(bool(s) && id > 0 && is_finite(p[0]) && is_finite(p[1]) &&
                    is_finite(p[2]),
                "Invalid node");
        require(ids.emplace(id, static_cast<PetscInt>(m.points.size())).second,
                "Duplicate node id");
        m.points.push_back(p);
      }
      std::getline(in, line);
      if (!line.empty() && line.back() == '\r')
        line.pop_back();
      require(line == "$EndNodes", "Missing EndNodes");
    } else if (line == "$Elements") {
      require(nodes && !elements, "Elements must follow Nodes and occur once");
      elements = true;
      std::getline(in, line);
      long long count = std::stoll(line);
      require(count > 0, "Invalid element count");
      for (long long i = 0; i < count; ++i) {
        std::getline(in, line);
        std::istringstream s(line);
        long long id;
        int type = 0, ntags = 0;
        s >> id >> type >> ntags;
        require(bool(s) && id > 0 && ntags >= 0 && ntags < 100, "Invalid element record");
        require(element_ids.insert(id).second, "Duplicate element id");
        require(type == 1 || type == 2 || type == 4 || type == 15,
                "Only linear tetrahedra/triangles/lines/points are supported");
        int physical = 0, value = 0;
        for (int t = 0; t < ntags; ++t) {
          s >> value;
          if (t == 0)
            physical = value;
        }
        int n = type == 4 ? 4 : type == 2 ? 3 : type == 1 ? 2 : 1;
        std::array<PetscInt, 4> v{};
        for (int j = 0; j < n; ++j) {
          long long node = 0;
          s >> node;
          require(ids.count(node) > 0, "Unknown node in element");
          v[j] = ids.at(node);
        }
        std::string extra;
        require(bool(s) && !(s >> extra), "Invalid element connectivity");
        if (type == 4) {
          require(valid_material(physical),
                  "Volume physical tags must be 1 (plasma) or 2..999 (dielectrics)");
          m.cells.push_back({v, physical});
        } else if (type == 2) {
          require(physical == 10 || physical == 11 || physical == 20 || physical == 30 ||
                      physical == 50 || valid_floating_tag(physical),
                  "Unknown/reserved surface physical tag");
          Face key = {v[0], v[1], v[2]};
          std::sort(key.begin(), key.end());
          require(m.faces.emplace(key, physical).second, "Duplicate surface triangle");
        }
      }
      std::getline(in, line);
      if (!line.empty() && line.back() == '\r')
        line.pop_back();
      require(line == "$EndElements", "Missing EndElements");
    } else if (line.size() > 1 && line[0] == '$' && line.rfind("$End", 0) != 0) {
      const std::string end = "$End" + line.substr(1);
      bool found = false;
      while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
          line.pop_back();
        if (line == end) {
          found = true;
          break;
        }
      }
      require(found, "Unterminated Gmsh section");
    }
  }
  require(format && nodes && elements && !m.cells.empty(), "Incomplete Gmsh mesh");
  return m;
}
void write_gmsh(const RawMesh &m, const std::string &path) {
  std::ofstream out(path);
  require(bool(out), "Cannot write mesh: " + path);
  out << std::setprecision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << m.points.size() << '\n';
  for (std::size_t i = 0; i < m.points.size(); ++i)
    out << i + 1 << ' ' << m.points[i][0] << ' ' << m.points[i][1] << ' ' << m.points[i][2] << '\n';
  out << "$EndNodes\n$Elements\n" << m.faces.size() + m.cells.size() << '\n';
  std::size_t id = 0;
  for (const auto &f : m.faces)
    out << ++id << " 2 2 " << f.second << ' ' << f.second << ' ' << f.first[0] + 1 << ' '
        << f.first[1] + 1 << ' ' << f.first[2] + 1 << '\n';
  for (const auto &c : m.cells)
    out << ++id << " 4 2 " << c.material << ' ' << c.material << ' ' << c.v[0] + 1 << ' '
        << c.v[1] + 1 << ' ' << c.v[2] + 1 << ' ' << c.v[3] + 1 << '\n';
  out << "$EndElements\n";
  require(bool(out), "Failed to write mesh");
}

Mesh distribute(RawMesh raw, MPI_Comm comm, MeshOptions options) {
  static_assert(std::is_trivially_copyable<Cell>::value, "Cell wire format must be POD");
  Mesh m;
  m.comm = comm;
  m.options = options;
  for (int value : options.periodic)
    require(value == 0 || value == 1, "Periodic flags must be 0 or 1");
  MPI_Comm_rank(comm, &m.rank);
  MPI_Comm_size(comm, &m.size);
  std::vector<Cell> packed;
  std::vector<int> counts(m.size), offsets(m.size);
  std::vector<PetscInt> owners(m.size);
  if (m.rank == 0) {
    require(raw.cells.size() >= static_cast<std::size_t>(m.size),
            "Need at least one tetrahedron per rank");
    require(raw.points.size() <= static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()),
            "Too many nodes for this PETSc index width");
    require(raw.cells.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
            "Cell indexing exceeds INT_MAX");
    const int nc = static_cast<int>(raw.cells.size());
    const std::size_t nv = raw.points.size();
    m.global_nodes = static_cast<PetscInt>(nv);
    m.global_vertices = static_cast<PetscInt>(nv);
    m.global_cells = nc;
    std::map<Face, std::vector<std::pair<int, int>>> adjacent;
    std::set<std::array<PetscInt, 4>> unique_cells;
    std::vector<Cell> cells(nc);
    V3 lo = raw.points.at(0), hi = lo;
    for (const auto &x : raw.points)
      for (int d = 0; d < 3; ++d) {
        require(is_finite(x[d]), "Nonfinite node");
        lo[d] = std::min(lo[d], x[d]);
        hi[d] = std::max(hi[d], x[d]);
      }
    for (int d = 0; d < 3; ++d)
      require(hi[d] > lo[d], "Mesh must be three dimensional");
    m.lower = lo;
    m.upper = hi;
    std::vector<std::pair<std::uint64_t, int>> order;
    for (int c = 0; c < nc; ++c) {
      auto &cell = cells[c];
      cell.id = c;
      cell.material = raw.cells[c].material;
      require(valid_material(cell.material), "Unsupported material");
      auto key = raw.cells[c].v;
      std::sort(key.begin(), key.end());
      require(unique_cells.insert(key).second, "Duplicate tetrahedron");
      for (int i = 0; i < 4; ++i) {
        require(raw.cells[c].v[i] >= 0 && static_cast<std::size_t>(raw.cells[c].v[i]) < nv,
                "Invalid vertex index");
        cell.x[i] = raw.points[raw.cells[c].v[i]];
      }
      cell.geometry();
      order.emplace_back(morton(cell.center(), lo, hi), c);
      for (int f = 0; f < 4; ++f)
        adjacent[face_key(raw.cells[c], f)].emplace_back(c, f);
    }
    for (const auto &f : raw.faces)
      require(adjacent.count(f.first) > 0, "Orphan surface triangle");
    std::vector<PetscInt> parent(nv);
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](PetscInt v) {
      while (parent[v] != v) {
        parent[v] = parent[parent[v]];
        v = parent[v];
      }
      return v;
    };
    struct PeriodicLink {
      int cell, face;
      V3 shift;
    };
    std::map<Face, PeriodicLink> periodic_links;
    const double tolerance = 1e-10 * norm(hi - lo);
    for (int axis = 0; axis < 3; ++axis) {
      if (!options.periodic[axis])
        continue;
      const int a = (axis + 1) % 3, b = (axis + 2) % 3;
      using Key = std::array<long long, 2>;
      const auto key = [&](const V3 &x) -> Key {
        return {std::llround((x[a] - lo[a]) / tolerance), std::llround((x[b] - lo[b]) / tolerance)};
      };
      std::map<Key, std::vector<PetscInt>> low;
      for (std::size_t v = 0; v < nv; ++v)
        if (std::abs(raw.points[v][axis] - lo[axis]) < tolerance)
          low[key(raw.points[v])].push_back(v);
      std::map<PetscInt, PetscInt> high_to_low;
      std::set<PetscInt> used;
      for (std::size_t v = 0; v < nv; ++v) {
        const auto &x = raw.points[v];
        if (std::abs(x[axis] - hi[axis]) >= tolerance)
          continue;
        const auto k = key(x);
        PetscInt match = -1;
        for (int da = -1; da <= 1; ++da)
          for (int db = -1; db <= 1; ++db) {
            const auto it = low.find({k[0] + da, k[1] + db});
            if (it == low.end())
              continue;
            for (auto candidate : it->second) {
              const auto &y = raw.points[candidate];
              if (std::abs(x[a] - y[a]) < tolerance && std::abs(x[b] - y[b]) < tolerance) {
                require(match < 0, "Ambiguous periodic node pairing");
                match = candidate;
              }
            }
          }
        require(match >= 0 && used.insert(match).second,
                "Periodic planes need matching geometric nodes");
        high_to_low[v] = match;
        const auto rv = root(v), rm = root(match);
        parent[std::max(rv, rm)] = std::min(rv, rm);
      }
      std::size_t low_count = 0;
      for (const auto &entry : low)
        low_count += entry.second.size();
      require(used.size() == low_count && low_count > 0,
              "Periodic planes have different node sets");
      for (const auto &entry : adjacent) {
        if (entry.second.size() != 1)
          continue;
        bool high = true;
        Face mapped{};
        for (int i = 0; i < 3; ++i) {
          const auto it = high_to_low.find(entry.first[i]);
          if (it == high_to_low.end()) {
            high = false;
            break;
          }
          mapped[i] = it->second;
        }
        if (!high)
          continue;
        std::sort(mapped.begin(), mapped.end());
        const auto it = adjacent.find(mapped);
        require(it != adjacent.end() && it->second.size() == 1,
                "Periodic planes need matching triangle connectivity");
        const auto [hc, hf] = entry.second.front();
        const auto [lc, lf] = it->second.front();
        require(cells[hc].material == cells[lc].material,
                "Periodic faces have different materials");
        V3 shift{};
        shift[axis] = hi[axis] - lo[axis];
        require(periodic_links.emplace(entry.first, PeriodicLink{lc, lf, -1. * shift}).second &&
                    periodic_links.emplace(mapped, PeriodicLink{hc, hf, shift}).second,
                "Duplicate periodic face");
      }
    }
    std::sort(order.begin(), order.end());
    std::vector<int> cell_rank(nc), cell_local(nc), num(m.size), node_owner(nv, m.size),
        node_bc(nv, 0);
    for (int k = 0; k < nc; ++k) {
      int r = static_cast<int>(static_cast<long long>(k) * m.size / nc);
      int c = order[k].second;
      cells[c].order = k;
      cell_rank[c] = r;
      cell_local[c] = num[r]++;
      for (auto v : raw.cells[c].v)
        node_owner[v] = std::min(node_owner[v], r);
    }
    std::vector<std::vector<int>> graph(nc);
    std::map<int, int> body_cell;
    for (const auto &entry : adjacent) {
      const auto &refs = entry.second;
      require(refs.size() <= 2, "Non-manifold face");
      auto tagged = raw.faces.find(entry.first);
      const int tag = tagged == raw.faces.end() ? 0 : tagged->second;
      if (refs.size() == 2) {
        const int a = refs[0].first, b = refs[1].first;
        const bool interface = plasma_interface(cells[a].material, cells[b].material);
        require(tag == 0 || (tag == 30 && interface),
                "Interior surface tag must match a plasma/dielectric interface");
        for (int side = 0; side < 2; ++side) {
          const auto [c, f] = refs[side];
          const int other = refs[1 - side].first;
          cells[c].neighbor_rank[f] = cell_rank[other];
          cells[c].neighbor_cell[f] = cell_local[other];
          cells[c].neighbor_order[f] = cells[other].order;
          cells[c].boundary[f] = interface ? 30 : 0;
          graph[c].push_back(other);
        }
      } else {
        const auto link = periodic_links.find(entry.first);
        if (link != periodic_links.end()) {
          const auto [c, f] = refs[0];
          const int other = link->second.cell;
          cells[c].neighbor_rank[f] = cell_rank[other];
          cells[c].neighbor_cell[f] = cell_local[other];
          cells[c].neighbor_order[f] = cells[other].order;
          cells[c].neighbor_shift[f] = link->second.shift;
          cells[c].boundary[f] = 40;
          graph[c].push_back(other);
          continue;
        }
        const bool floating = std::find(options.floating_tags.begin(), options.floating_tags.end(),
                                        tag) != options.floating_tags.end();
        const bool reservoir = std::find(options.reservoir_tags.begin(), options.reservoir_tags.end(),
                                         tag) != options.reservoir_tags.end();
        require(tag == 10 || tag == 11 || tag == 20 || tag == 50 || floating || reservoir,
                "Every exterior face needs tag 10, 11, 20, 50 or a declared floating/inflow tag");
        const auto [c, f] = refs[0];
        // A conducting shell can separate plasma volumes. Its single unknown
        // connects those components algebraically, even without a volume cell.
        if (floating) {
          require(valid_floating_tag(tag), "Floating tag collides with a reserved tag");
          const auto entry = body_cell.emplace(tag, c);
          if (!entry.second) {
            graph[c].push_back(entry.first->second);
            graph[entry.first->second].push_back(c);
          }
        }
        cells[c].neighbor_rank[f] = -1;
        cells[c].neighbor_cell[f] = -1;
        cells[c].neighbor_order[f] = -1;
        cells[c].boundary[f] = tag;
        if (tag == 10 || tag == 11) {
          for (auto v : entry.first) {
            require(node_bc[v] == 0 || node_bc[v] == tag, "Conflicting electrode tags on a vertex");
            node_bc[v] = tag;
          }
        }
      }
    }
    std::vector<int> queue = {0};
    std::vector<bool> visited(nc, false);
    visited[0] = true;
    for (std::size_t i = 0; i < queue.size(); ++i)
      for (int c : graph[queue[i]])
        if (!visited[c]) {
          visited[c] = true;
          queue.push_back(c);
        }
    require(queue.size() == cells.size(), "Mesh must be connected through faces or floating bodies");
    for (std::size_t v = 0; v < nv; ++v) {
      require(node_owner[v] < m.size, "Unused mesh vertex");
      const auto canonical = root(v);
      node_owner[canonical] = std::min(node_owner[canonical], node_owner[v]);
      if (node_bc[v] != 0) {
        require(node_bc[canonical] == 0 || node_bc[canonical] == node_bc[v],
                "Conflicting Dirichlet tags at periodic node");
        node_bc[canonical] = node_bc[v];
      }
    }
    m.global_nodes = 0;
    for (std::size_t v = 0; v < nv; ++v)
      if (root(v) == static_cast<PetscInt>(v)) {
        ++owners[node_owner[v]];
        ++m.global_nodes;
      }
    std::vector<PetscInt> starts(m.size), next(m.size), renumber(nv);
    for (int r = 1; r < m.size; ++r)
      starts[r] = starts[r - 1] + owners[r - 1];
    next = starts;
    for (std::size_t v = 0; v < nv; ++v)
      if (root(v) == static_cast<PetscInt>(v))
        renumber[v] = next[node_owner[v]]++;
    for (std::size_t v = 0; v < nv; ++v)
      renumber[v] = renumber[root(v)];
    std::vector<int> begin(m.size);
    for (int r = 1; r < m.size; ++r)
      begin[r] = begin[r - 1] + num[r - 1];
    packed.resize(nc);
    for (int c = 0; c < nc; ++c) {
      for (int i = 0; i < 4; ++i) {
        auto v = raw.cells[c].v[i];
        cells[c].gid[i] = renumber[v];
        cells[c].vertex[i] = v;
        cells[c].node_boundary[i] = node_bc[root(v)];
      }
      packed[begin[cell_rank[c]] + cell_local[c]] = cells[c];
    }
    for (int r = 0; r < m.size; ++r) {
      counts[r] = num[r];
      offsets[r] = begin[r];
    }
    mpi_count(packed.size());
  }
  MPI_Bcast(&m.global_nodes, 1, MPIU_INT, 0, comm);
  MPI_Bcast(&m.global_vertices, 1, MPIU_INT, 0, comm);
  MPI_Bcast(m.lower.data(), 3, MPI_DOUBLE, 0, comm);
  MPI_Bcast(m.upper.data(), 3, MPI_DOUBLE, 0, comm);
  MPI_Bcast(&m.global_cells, 1, MPIU_INT, 0, comm);
  MPI_Scatter(owners.data(), 1, MPIU_INT, &m.owned_nodes, 1, MPIU_INT, 0, comm);
  int count = 0;
  MPI_Scatter(counts.data(), 1, MPI_INT, &count, 1, MPI_INT, 0, comm);
  m.cells.resize(count);
  const MpiRecord<Cell> record;
  MPI_Scatterv(packed.data(), counts.data(), offsets.data(), record, m.cells.data(), count,
               record, 0, comm);
  m.cell_offsets.resize(m.size + 1);
  for (int r = 0; r <= m.size; ++r)
    m.cell_offsets[r] = (static_cast<long long>(r) * m.global_cells + m.size - 1) / m.size;
  m.refresh_local_nodes();
  PetscInt first = 0;
  MPI_Exscan(&m.owned_nodes, &first, 1, MPIU_INT, MPI_SUM, comm);
  if (m.rank == 0)
    first = 0;
  std::map<PetscInt, Node> field_nodes;
  for (const auto &node : m.nodes)
    if (node.gid >= first && node.gid < first + m.owned_nodes)
      field_nodes.emplace(node.gid, node);
  for (const auto &entry : field_nodes)
    m.field_nodes.push_back(entry.second);
  require(m.field_nodes.size() == static_cast<std::size_t>(m.owned_nodes),
          "Missing owned field node");
  double h = std::numeric_limits<double>::max();
  for (const auto &c : m.cells)
    for (const auto &gradient : c.grad)
      h = std::min(h, 1 / norm(gradient));
  MPI_Allreduce(&h, &m.hmin, 1, MPI_DOUBLE, MPI_MIN, comm);
  return m;
}

void Mesh::refresh_local_nodes() {
  refresh_walk_cells();
  std::map<PetscInt, Node> nodes;
  for (const auto &node : field_nodes)
    nodes.emplace(node.vertex, node);
  for (const auto &c : cells)
    for (int i = 0; i < 4; ++i) {
      nodes.emplace(c.vertex[i], Node{c.gid[i], c.x[i], c.node_boundary[i], c.vertex[i]});
    }
  std::unordered_map<PetscInt, int> index;
  this->nodes.clear();
  for (const auto &entry : nodes) {
    index[entry.first] = mpi_count(this->nodes.size());
    this->nodes.push_back(entry.second);
  }
  for (auto &c : cells)
    for (int i = 0; i < 4; ++i)
      c.node[i] = index.at(c.vertex[i]);
}
namespace {
// Flights pass this face of a cell, into another cell or through a periodic boundary.
bool passes(const WalkCell &c, int face) {
  return c.material == 1 && (c.boundary[face] <= 0 || c.boundary[face] == 40);
}
} // namespace
void Mesh::refresh_walk_cells() {
  tagged_cells.clear();
  for (std::size_t c = 0; c < cells.size(); ++c)
    if (std::any_of(cells[c].boundary.begin(), cells[c].boundary.end(), [](int tag) { return tag > 0; }))
      tagged_cells.push_back(static_cast<int>(c));
  walk_cells.clear();
  halo_home.clear();
  walk_cells.reserve(cells.size());
  for (const auto &c : cells) walk_cells.emplace_back(c);
  require(halo_layers >= 0, "halo_layers must be nonnegative");
  if (size == 1 || halo_layers == 0) {
    link_walk_cells();
    return find_flight_neighbors(0);
  }
  require(cell_offsets.size() == static_cast<std::size_t>(size + 1) &&
              cell_offsets[rank + 1] - cell_offsets[rank] == static_cast<PetscInt>(cells.size()),
          "Halo cells need the current cell offsets");
  const auto home = [&](PetscInt order) {
    const int owner = static_cast<int>(
        std::upper_bound(cell_offsets.begin(), cell_offsets.end(), order) - cell_offsets.begin()) - 1;
    require(owner >= 0 && owner < size, "Invalid neighbor order");
    return CellHome{owner, static_cast<int>(order - cell_offsets[owner])};
  };
  struct Request { int rank, cell; };
  struct Reply {
    PetscInt order;
    std::array<PetscInt, 4> neighbor_order;
    WalkCell cell;
  };
  std::vector<std::array<PetscInt, 4>> neighbor_orders;
  neighbor_orders.reserve(cells.size());
  for (const auto &c : cells) neighbor_orders.push_back(c.neighbor_order);
  std::unordered_map<PetscInt, int> halo; // order -> index in walk_cells
  std::size_t scanned = 0, near_halo = 0;
  for (int layer = 0; layer < halo_layers; ++layer) {
    std::set<PetscInt> missing;
    for (; scanned < walk_cells.size(); ++scanned)
      for (int f = 0; f < 4; ++f) {
        const auto order = neighbor_orders[scanned][f];
        if (order < 0 || !passes(walk_cells[scanned], f) || halo.count(order) ||
            (order >= cell_offsets[rank] && order < cell_offsets[rank + 1]))
          continue;
        missing.insert(order);
      }
    std::vector<std::vector<Request>> requests(size);
    for (const auto order : missing) {
      const auto owner = home(order);
      requests[owner.rank].push_back({rank, owner.cell});
    }
    std::vector<std::vector<Reply>> replies(size);
    for (const auto &request : exchange_records(std::move(requests), comm)) {
      const auto &c = cells.at(request.cell);
      replies[request.rank].push_back({cell_offsets[rank] + request.cell, c.neighbor_order, WalkCell(c)});
    }
    auto received = exchange_records(std::move(replies), comm);
    require(received.size() == missing.size(), "Incomplete halo reply");
    // The layout must not depend on the order in which replies arrive.
    std::sort(received.begin(), received.end(),
              [](const Reply &a, const Reply &b) { return a.order < b.order; });
    for (const auto &reply : received) {
      halo.emplace(reply.order, mpi_count(walk_cells.size()));
      walk_cells.push_back(reply.cell);
      neighbor_orders.push_back(reply.neighbor_order);
      halo_home.push_back(home(reply.order));
    }
    if (layer < near_layers) near_halo = halo_home.size();
  }
  for (std::size_t i = 0; i < walk_cells.size(); ++i)
    for (int f = 0; f < 4; ++f) {
      const auto order = neighbor_orders[i][f];
      if (order < 0) continue;
      const auto found = halo.find(order);
      const auto owner = found == halo.end() ? home(order) : CellHome{rank, found->second};
      walk_cells[i].neighbor_rank[f] = owner.rank;
      walk_cells[i].neighbor_cell[f] = owner.cell;
    }
  link_walk_cells();
  find_flight_neighbors(near_halo);
}
void Mesh::find_flight_neighbors(std::size_t near_halo) {
  flight_neighbors = {};
  if (size == 1) return;
  enum { none, distant, close };
  std::vector<int> sends(size, none), receives(size);
  for (const auto &c : walk_cells)
    for (int f = 0; f < 4; ++f)
      if (passes(c, f) && c.neighbor_rank[f] >= 0) sends.at(c.neighbor_rank[f]) = distant;
  for (std::size_t i = 0; i < halo_home.size(); ++i) sends.at(halo_home[i].rank) = distant;
  for (std::size_t i = 0; i < near_halo; ++i) sends[halo_home[i].rank] = close;
  if (halo_home.empty()) std::replace(sends.begin(), sends.end(), int(distant), int(close));
  sends[rank] = none;
  MPI_Alltoall(sends.data(), 1, MPI_INT, receives.data(), 1, MPI_INT, comm);
  auto &found = flight_neighbors;
  for (int r = 0; r < size; ++r) {
    if (sends[r]) found.targets.push_back(r);
    if (sends[r] == close) found.near_targets.push_back(r);
    if (receives[r]) found.sources.push_back(r);
    if (receives[r] == close) found.near_sources.push_back(r);
  }
}
void Mesh::link_walk_cells() {
  walk_links.resize(walk_cells.size());
  for (std::size_t i = 0; i < walk_cells.size(); ++i) {
    auto &c = walk_cells[i];
    // Zero leaves a flight that starts here to the checks of the scalar walk.
    if (c.material != 1) c.walk_error_scale = 0;
    for (int f = 0; f < 4; ++f) {
      const auto next = c.neighbor_cell[f];
      const bool plain = passes(c, f) &&
                         c.neighbor_shift[f] == V3{} && c.neighbor_rank[f] == rank && next >= 0 &&
                         static_cast<std::size_t>(next) < walk_cells.size() && walk_cells[next].material == 1;
      walk_links[i][f] = plain ? next : -1;
    }
  }
}
} // namespace ps
