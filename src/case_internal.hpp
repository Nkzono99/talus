#pragma once
#include "plasmasim/case.hpp"
#include <toml.hpp>
namespace ps {
struct CaseConfig::Data {
  toml::table input, scene;
  std::map<std::string,std::string> applied_keys;
};
RawMesh case_kuhn(const toml::table &scene, bool validate_only=false);
RawMesh case_builtin(const toml::table &scene, bool validate_only=false);
void validate_case_geometry(CaseConfig &config);
std::string mesh_digest(const RawMesh &mesh);
std::string distributed_mesh_digest(const Mesh &mesh);
}
