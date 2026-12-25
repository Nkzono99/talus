#pragma once
#include "talus/case.hpp"
#include <toml.hpp>
namespace ps {
struct CaseConfig::Data {
  toml::table input, scene, sizing;
  std::map<std::string,std::string> applied_keys;
};
RawMesh case_kuhn(const toml::table &scene, bool validate_only=false);
RawMesh case_builtin(const toml::table &scene, bool validate_only=false);
bool case_builtin_rounded_features(const toml::table &scene);
void case_builtin_auto_scope(const toml::table &scene);
void validate_case_geometry(CaseConfig &config);
void automatic_sizes(CaseConfig &config);
std::string mesh_digest(const RawMesh &mesh);
std::string distributed_mesh_digest(const Mesh &mesh);
void verify_case(MPI_Comm);
}
