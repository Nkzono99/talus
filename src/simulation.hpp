#pragma once
#include "talus/case.hpp"
#include "talus/data_export.hpp"

namespace ps {
// The two things that the program does. Both read their options from the PETSc database.
// Runs the built-in checks that a -verify... option selects; false without such an option.
bool run_verification_mode(bool allow_unused);
// Reads or generates the mesh, sets up or restores the state, and advances it to the last step.
void run_simulation(CaseArguments &, DataExport &, bool allow_unused, int mpi_thread_level);
} // namespace ps
