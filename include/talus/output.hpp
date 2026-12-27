#pragma once
#include "particles.hpp"
#include <fstream>

namespace ps {
void write_output(const Mesh &, const Field &, const ParticleSet &, const std::string &, int step);
void verify(MPI_Comm comm);
void verify_hybrid(MPI_Comm comm);
void verify_extensions(MPI_Comm comm, const std::string &directory);
void verify_conduction(MPI_Comm comm, const std::string &directory);
void verify_external(MPI_Comm comm);
void verify_physics(MPI_Comm comm);
void verify_shadowing(MPI_Comm comm);
void verify_reservoirs(MPI_Comm comm, const std::string &directory);
void verify_boundaries(MPI_Comm comm);
void verify_exterior_dielectric(MPI_Comm,const std::string &coarse,const std::string &fine);
} // namespace ps
