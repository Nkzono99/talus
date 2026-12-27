#include "run_options.hpp"
#include "simulation.hpp"
#include "talus/memory_policy.hpp"
#include "talus/options.hpp"
#include "talus/parallel.hpp"
#include <iostream>

namespace {
// Answers -help [FILTER] and -version before PETSc starts.
bool answer_question(int argc, char **argv, int rank) {
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const bool version = arg == "--version" || arg == "-version";
    if (!version && arg != "-help" && arg != "--help") continue;
    if (rank == 0 && version)
      std::cout << "talus " << TALUS_VERSION << '\n';
    else if (rank == 0)
      std::cout << ps::option_help(i + 1 < argc && argv[i + 1][0] != '-' ? argv[i + 1] : "");
    return true;
  }
  return false;
}
void run(ps::CaseArguments &case_args, ps::DataExport &data_export, int rank, int mpi_thread_level) {
  if (ps::flag_option("-check_case")) {
    ps::require(case_args.active, "-check_case requires a case TOML");
    if (rank == 0) std::cout << case_args.config.json() << '\n';
    return;
  }
  const bool allow_unused = ps::flag_option("-allow_unused_options");
  if (ps::has_option("-help")) return; // from an options file; PETSc has printed its help
#if defined(PETSC_USE_DEBUG)
  if (rank == 0)
    std::cerr << "Performance warning: linked PETSc is a debug build; see "
                 "docs/performance.md for an optimized build.\n";
#endif
  if (!ps::run_verification_mode(allow_unused)) ps::run_simulation(case_args, data_export, allow_unused, mpi_thread_level);
}
} // namespace

int main(int argc, char **argv) {
  ps::DataExport data_export(argc, argv);
  ps::keep_pages_in_place(); // before MPI starts threads, and not for the receiving programs, which inherit it
  ps::MpiRuntime runtime(argc, argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  try {
    PETSC_COMM_WORLD = data_export.open();
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (answer_question(argc, argv, rank)) {
      data_export.close();
      return 0;
    }
    ps::CaseArguments case_args(argc, argv);
    int option_argc = static_cast<int>(case_args.arguments.size());
    char **option_argv = case_args.pointers.data();
    ps::require(!PetscInitialize(&option_argc, &option_argv, nullptr, nullptr), "Cannot initialize PETSc");
    case_args.apply();
    run(case_args, data_export, rank, runtime.provided); // destroys its PETSc objects before PetscFinalize
    PetscFinalize();
    data_export.close();
    return 0;
  } catch (const std::exception &e) {
    data_export.abort(e.what(), rank);
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }
}
