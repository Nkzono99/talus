#pragma once
#include "mesh.hpp"

namespace ps {
// Conforming spherical shells used by analytic tests and the explicit benchmark.
// A gap between shell intervals represents the finite thickness of a conductor.
RawMesh floating_shell_mesh(int angular, const std::vector<std::array<double, 2>> &shells,
                            int radial, const std::vector<std::array<int, 2>> &tags);
void verify_floating(MPI_Comm, const std::string &directory);
}
