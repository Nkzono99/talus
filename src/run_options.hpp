#pragma once
#include "talus/balance.hpp"
#include "talus/case.hpp"
#include "talus/state_io.hpp"

namespace ps {
// Readers of single options. Every name is registered in include/talus/options.def.
int int_option(const char *name, int value);
double real_option(const char *name, double value);
std::string string_option(const char *name, const std::string &value);
bool flag_option(const char *name, bool value = false);
bool has_option(const char *name);
// Stops at options that nothing has read, or that the selected mode ignores; allow only warns.
void validate_unused_options(bool allow, const std::vector<std::string> &ignored = {});

// Everything that the command line, the case file and the restarted state settle before the mesh exists.
struct RunOptions {
  std::string restart, restart_overrides; // the state to continue, and the options that changed it
  RunState state;                         // settings kept in every checkpoint
  Physics physics;                        // as given; ParticleSet fills in the macro weights
  // Mesh: a Gmsh file, the mesh of a saved state, the case file, or the built-in slab.
  std::string mesh_file, mesh_state, write_mesh;
  int n = 8, halo_layers = 4;
  double amplitude = .06, grading = 1.5;
  bool dielectric = true, periodic_set = false, case_mesh = false, distributed_mesh = false;
  MeshOptions mesh;
  BalanceOptions balance;
  int initial_step = 0, steps = 20, particle_sort_every = 0;
  std::string output, format;
  int output_every = 0, checkpoint_every = 0, phase_every = 0;
  std::vector<std::string> ignored; // options without effect in the selected mode

  bool restarted() const { return !restart.empty(); }
  bool writes(const char *kind) const { return format == kind || format == "both"; }
};
RunOptions read_run_options(const CaseArguments &);
// The options that -mesh_only leaves without effect. A case describes the whole run, so its own
// options are not among them, and count as read.
std::vector<std::string> mesh_only_ignored_options(const CaseArguments &);
// The options of surfaces and electrodes that the mesh does not have. Collective.
std::vector<std::string> absent_surface_options(const Mesh &, const Physics &);
} // namespace ps
