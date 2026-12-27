#pragma once
#include "mesh.hpp"
#include <memory>
#include <string>
#include <map>
namespace ps {
struct CaseUnits {
  double density_m3=0, temperature_ev=0;
  std::map<std::string,double> scales;
  CaseUnits(double n=0, double t=0);
  double factor(const std::string &unit) const;
};
struct CaseConfig {
  struct Data;
  std::shared_ptr<Data> data;
  CaseUnits units;
  std::string path, input_text, case_sha256, mesh_sha256, mesh_hash_kind, cache_key, mesh_mode;
  std::string generator_reason;
  std::map<std::string,std::string> options, sources;
  std::map<std::string,int> surfaces;
  static CaseConfig read(const std::string &path);
  bool generates_mesh() const;
  RawMesh make_mesh(bool validate_only=false) const;
  // The slab mesh fills the unit cube, and its boundaries are given. Takes the options of the run.
  void require_unit_box(const std::map<std::string,std::string> &options) const;
  // Fields that [export] cannot give to this run. Field refuses them too, also after a restart.
  void require_external_fields(const std::map<std::string,std::string> &options) const;
  void select_mesh(bool external_override=false);
  void write_resolved(const std::string &output, const std::map<std::string,std::string> &final,
                      const std::map<std::string,std::string> &origins) const;
  std::string json() const;
};
// The [export] table of a case file as JSON; empty without one. CaseConfig::read reports an unreadable file.
std::string export_settings(const std::string &path);
std::string sha256(const std::string &text);
std::string file_sha256(const std::string &path);
// Returns a PETSc argument vector with options files before command-line overrides.
// No changes are made for legacy invocations without a case or CLI alias.
struct CaseArguments {
  CaseConfig config;
  bool active=false;
  std::vector<std::string> arguments;
  std::vector<char *> pointers;
  std::map<std::string,std::string> origins;
  CaseArguments(int argc, char **argv);
  // The case file that argument i of the program names: -case FILE, or FILE.toml in the first place. Else empty.
  static std::string file(int argc, char **argv, int i);
  void apply();
  void write_resolved(const std::string &output, const std::string &mesh) const;
};
}
