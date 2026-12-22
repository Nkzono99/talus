#include "talus/output.hpp"
#include <filesystem>
#include <iomanip>
#include <sstream>

namespace ps {
namespace {
std::string piece(int step, int rank) {
  std::ostringstream s;
  s << std::setfill('0') << std::setw(6) << step << "_r" << std::setw(5) << rank;
  return s.str();
}
void begin_array(std::ostream &s, const char *name, const char *type = "Float64",
                 int components = 1) {
  s << "<DataArray type=\"" << type << "\" Name=\"" << name << "\" NumberOfComponents=\""
    << components << "\" format=\"ascii\">\n";
}
void end_array(std::ostream &s) {
  s << "\n</DataArray>\n";
}
void p_array(std::ostream &s, const char *name, const char *type = "Float64", int components = 1) {
  s << "<PDataArray type=\"" << type << "\" Name=\"" << name << "\" NumberOfComponents=\""
    << components << "\"/>\n";
}
} // namespace
void write_output(const Mesh &m, const Field &f, const ParticleSet &p, const std::string &dir,
                  int step) {
  if (m.rank == 0)
    std::filesystem::create_directories(dir);
  MPI_Barrier(m.comm);
  std::ofstream out(dir + "/field_" + piece(step, m.rank) + ".vtu");
  require(bool(out), "Cannot write field output");
  out << std::setprecision(17);
  out << "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" "
         "byte_order=\"LittleEndian\"><UnstructuredGrid>\n<Piece NumberOfPoints=\""
      << m.nodes.size() << "\" NumberOfCells=\"" << m.cells.size() << "\">\n<Points>\n";
  begin_array(out, "Points", "Float64", 3);
  for (const auto &n : m.nodes)
    out << n.x[0] << ' ' << n.x[1] << ' ' << n.x[2] << '\n';
  end_array(out);
  out << "</Points>\n<Cells>\n";
  begin_array(out, "connectivity", "Int64");
  for (const auto &c : m.cells)
    for (int n : c.node)
      out << n << ' ';
  end_array(out);
  begin_array(out, "offsets", "Int64");
  for (std::size_t i = 1; i <= m.cells.size(); ++i)
    out << 4 * i << ' ';
  end_array(out);
  begin_array(out, "types", "UInt8");
  for (std::size_t i = 0; i < m.cells.size(); ++i)
    out << 10 << ' ';
  end_array(out);
  out << "</Cells>\n<PointData>\n";
  begin_array(out, "phi");
  for (double v : f.potential)
    out << v << ' ';
  end_array(out);
  begin_array(out, "global_node", "Int64");
  for (const auto &n : m.nodes)
    out << n.gid << ' ';
  end_array(out);
  begin_array(out, "global_vertex", "Int64");
  for (const auto &n : m.nodes)
    out << n.vertex << ' ';
  end_array(out);
  out << "</PointData>\n<CellData>\n";
  begin_array(out, "E", "Float64", 3);
  for (const auto &e : f.electric)
    out << e[0] << ' ' << e[1] << ' ' << e[2] << '\n';
  end_array(out);
  begin_array(out, "epsilon_r");
  for (const auto &c : m.cells)
    out << f.epsilon(c) << ' ';
  end_array(out);
  begin_array(out, "material", "Int32");
  for (const auto &c : m.cells)
    out << c.material << ' ';
  end_array(out);
  begin_array(out, "global_cell", "Int64");
  for (const auto &c : m.cells)
    out << c.id << ' ';
  end_array(out);
  out << "</CellData></Piece></UnstructuredGrid></VTKFile>\n";
  out.close();
  require(bool(out), "Field output failed");
  std::vector<std::pair<int, int>> faces;
  for (std::size_t c = 0; c < m.cells.size(); ++c)
      for (int face = 0; face < 4; ++face)
        if ((m.cells[c].material == 1 && m.cells[c].boundary[face] == 30) ||
            f.options.floating.count(m.cells[c].boundary[face]))
          faces.emplace_back(static_cast<int>(c), face);
  std::ofstream surface(dir + "/surface_" + piece(step, m.rank) + ".vtp");
  require(bool(surface), "Cannot write surface output");
  surface << std::setprecision(17);
  surface << "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"0.1\" "
             "byte_order=\"LittleEndian\"><PolyData><Piece NumberOfPoints=\""
          << 3 * faces.size() << "\" NumberOfPolys=\"" << faces.size()
          << "\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\"><Points>\n";
  begin_array(surface, "Points", "Float64", 3);
  for (auto [ci, face] : faces)
    for (int i = 0; i < 4; ++i)
      if (i != face) {
        const auto &x = m.cells[ci].x[i];
        surface << x[0] << ' ' << x[1] << ' ' << x[2] << '\n';
      }
  end_array(surface);
  surface << "</Points><Polys>\n";
  begin_array(surface, "connectivity", "Int64");
  for (std::size_t i = 0; i < 3 * faces.size(); ++i)
    surface << i << ' ';
  end_array(surface);
  begin_array(surface, "offsets", "Int64");
  for (std::size_t i = 1; i <= faces.size(); ++i)
    surface << 3 * i << ' ';
  end_array(surface);
  surface << "</Polys><CellData>\n";
  const auto surface_values = surface_fields(f, p, p.observables.options.filter);
  begin_array(surface, "boundary_tag", "Int32");
  for (auto [ci, face] : faces) surface << m.cells[ci].boundary[face] << ' ';
  end_array(surface);
  begin_array(surface, "charge");
  for (auto [ci, face] : faces) {
    const double q = m.cells[ci].area(face) * face_sigma(m, surface_values, ci, face);
    surface << q << ' ';
  }
  end_array(surface);
  begin_array(surface, "sigma_mean");
  for (auto [ci, face] : faces) {
    surface << face_sigma(m, surface_values, ci, face) << ' ';
  }
  end_array(surface);
  begin_array(surface, "E_normal_plasma");
  for (auto [ci, face] : faces)
    surface << -dot(f.electric[ci], m.cells[ci].outward(face)) << ' ';
  end_array(surface);
  const char *observable_names[] = {"potential", "normal_electric_raw", "normal_electric_flux", "normal_electric_filtered"};
  for (int k = 0; k < 4; ++k) {
    begin_array(surface, observable_names[k]);
    for (auto [ci, face] : faces)
      surface << face_fields(f, surface_values, ci, face)[k] << ' ';
    end_array(surface);
  }
  surface << "</CellData></Piece></PolyData></VTKFile>\n";
  surface.close();
  require(bool(surface), "Surface output failed");
  std::ofstream particles(dir + "/particles_" + piece(step, m.rank) + ".csv");
  require(bool(particles), "Cannot write particle output");
  particles << std::setprecision(17) << "id,species,cell,x,y,z,vx,vy,vz,weight,charge,mass\n";
  for (const auto &a : p.particles) {
    particles << a.id << ',' << a.species << ',' << m.cells[a.cell].id << ',' << a.x[0] << ','
              << a.x[1] << ',' << a.x[2] << ',' << a.v[0] << ',' << a.v[1] << ',' << a.v[2] << ','
              << a.weight << ',' << p.charge(a) << ',' << p.mass(a) << '\n';
    particles.flush();
  }
  particles.close();
  require(bool(particles), "Particle output failed");
  MPI_Barrier(m.comm);
  if (m.rank == 0) {
    std::ostringstream stamp;
    stamp << std::setfill('0') << std::setw(6) << step;
    std::ofstream master(dir + "/field_" + stamp.str() + ".pvtu");
    require(bool(master), "Cannot write field manifest");
    master << "<?xml version=\"1.0\"?><VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" "
              "byte_order=\"LittleEndian\"><PUnstructuredGrid GhostLevel=\"0\"><PPoints>\n";
    p_array(master, "Points", "Float64", 3);
    master << "</PPoints><PPointData>\n";
    p_array(master, "phi");
    p_array(master, "global_node", "Int64");
    p_array(master, "global_vertex", "Int64");
    master << "</PPointData><PCellData>\n";
    p_array(master, "E", "Float64", 3);
    p_array(master, "epsilon_r");
    p_array(master, "material", "Int32");
    p_array(master, "global_cell", "Int64");
    master << "</PCellData>\n";
    for (int r = 0; r < m.size; ++r)
      master << "<Piece Source=\"field_" << piece(step, r) << ".vtu\"/>\n";
    master << "</PUnstructuredGrid></VTKFile>\n";
    master.close();
    require(bool(master), "Field manifest failed");
    std::ofstream sm(dir + "/surface_" + stamp.str() + ".pvtp");
    require(bool(sm), "Cannot write surface manifest");
    sm << "<?xml version=\"1.0\"?><VTKFile type=\"PPolyData\" version=\"0.1\" "
          "byte_order=\"LittleEndian\"><PPolyData GhostLevel=\"0\"><PPoints>\n";
    p_array(sm, "Points", "Float64", 3);
    sm << "</PPoints><PCellData>\n";
    p_array(sm, "boundary_tag", "Int32");
    p_array(sm, "charge");
    p_array(sm, "sigma_mean");
    p_array(sm, "E_normal_plasma");
    for (const auto *name : observable_names) p_array(sm, name);
    sm << "</PCellData>\n";
    for (int r = 0; r < m.size; ++r)
      sm << "<Piece Source=\"surface_" << piece(step, r) << ".vtp\"/>\n";
    sm << "</PPolyData></VTKFile>\n";
    sm.close();
    require(bool(sm), "Surface manifest failed");
  }
}
} // namespace ps
