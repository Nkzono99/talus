#pragma once
#include "particles.hpp"
#include <fstream>

namespace ps {
void write_output(const Mesh &, const Field &, const ParticleSet &, const std::string &, int step);
void verify(MPI_Comm comm);
} // namespace ps
