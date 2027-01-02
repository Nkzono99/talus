#pragma once
#include "talus/case.hpp"
#include <array>
#include <toml.hpp>
namespace ps {
struct CaseConfig::Data {
  toml::table input, scene, sizing;
  std::map<std::string,std::string> applied_keys;
  // epsilon_r, conductivity and surface_conductivity of volume tags 3, 4, ...; NaN where the part has none.
  std::vector<std::array<double,3>> materials;
};
// The tag of an outer face: electrodes below and above, walls at the sides, or what boundary_models says.
inline int exterior_tag(const toml::table &domain, const toml::table &mesh, int axis, bool upper) {
  const auto model=mesh["boundary_models"][axis<2?"sides":upper?"top":"bottom"].value_or(std::string{});
  const bool open=model.empty()&&domain["boundary"]=="open";
  return model=="open"||open?50:model=="wall"||axis<2?20:upper?11:10;
}
RawMesh case_kuhn(const toml::table &scene, bool validate_only=false);
// selecting: for the automatic choice of the generator, with validate_only. A scene that the cutting may not manage is meshed to find out.
RawMesh case_builtin(const toml::table &scene, bool validate_only=false, bool selecting=false);
bool case_builtin_rounded_features(const toml::table &scene);
void case_builtin_auto_scope(const toml::table &scene);
void validate_case_geometry(CaseConfig &config);
void automatic_sizes(CaseConfig &config);
inline constexpr const char *material_keys[]={"epsilon_r","conductivity","surface_conductivity"};
std::string mesh_digest(const RawMesh &mesh);
std::string distributed_mesh_digest(const Mesh &mesh);
void verify_case(MPI_Comm);
}
