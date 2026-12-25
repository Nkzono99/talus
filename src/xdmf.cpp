#include "state_file.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>

namespace ps {
namespace {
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
} // namespace
void write_xdmf(const std::string &path, hsize_t cells, hsize_t faces, hsize_t particles, double time,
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
} // namespace ps
