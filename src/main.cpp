#include "run_options.hpp"
#include "simulation.hpp"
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
void run(ps::CaseArguments &case_args, int rank, int mpi_thread_level) {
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
  if (!ps::run_verification_mode(allow_unused)) ps::run_simulation(case_args, allow_unused, mpi_thread_level);
}
} // namespace

int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  try {
    if (answer_question(argc, argv, rank)) return 0;
    ps::CaseArguments case_args(argc, argv);
    int option_argc = static_cast<int>(case_args.arguments.size());
    char **option_argv = case_args.pointers.data();
    if (PetscInitialize(&option_argc, &option_argv, nullptr, nullptr)) return 1;
    case_args.apply();
    run(case_args, rank, runtime.provided); // destroys its PETSc objects before PetscFinalize
    PetscFinalize();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    // Case files are read before PetscInitialize; PETSC_COMM_WORLD is null then.
    PetscBool petsc_ready = PETSC_FALSE;
    PetscInitialized(&petsc_ready);
    MPI_Abort(petsc_ready ? PETSC_COMM_WORLD : MPI_COMM_WORLD, 1);
    return 1;
  }
}
