#pragma once
#include "particles.hpp"

namespace ps {
struct RunState {
  int step = 0;
  double dt = .005, epsilon = 4, bottom = 0, top = 0, initial_charge = 0;
  Physics physics;
  FieldOptions field;
  SurfaceOptions surface;
  EmaOptions ema;
};
// Complete-step state: collective, typed HDF5 hyperslabs, committed by atomic rename.
void write_state(const Mesh &, const Field &, const ParticleSet &, const RunState &,
                 const std::string &path);
RunState read_run_state(const std::string &path, MPI_Comm);
Mesh read_mesh_state(const std::string &path, MPI_Comm);
void restore_state(const std::string &path, ParticleSet &, Field &);
std::string step_file(const std::string &directory, const std::string &prefix, int step);
void verify_state_io(MPI_Comm, const std::string &directory);
} // namespace ps
