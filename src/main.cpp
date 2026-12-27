#include "run_options.hpp"
#include "simulation.hpp"
#include "talus/options.hpp"
#include "talus/parallel.hpp"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <memory>
#include <thread>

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
// Runs before MPI_Init, where every process meets the same error. The first one reports it. The others wait:
// a launcher that ends the job at the first failure would otherwise do so before the report is written.
std::unique_ptr<ps::DataExport> start_data_export(int argc, char **argv) {
  try {
    return std::make_unique<ps::DataExport>(argc, argv);
  } catch (const std::exception &e) {
    const int process = ps::DataExport::launch_rank();
    if (process > 0) std::this_thread::sleep_for(std::chrono::seconds(2));
    std::cerr << "talus rank " << std::max(process, 0) << ": " << e.what() << std::endl;
    return nullptr;
  }
}
} // namespace

int main(int argc, char **argv) {
  const auto data_export = start_data_export(argc, argv);
  if (!data_export) return 1;
  ps::MpiRuntime runtime(argc, argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  try {
    PETSC_COMM_WORLD = data_export->open();
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (answer_question(argc, argv, rank)) {
      data_export->close();
      return 0;
    }
    ps::CaseArguments case_args(argc, argv);
    int option_argc = static_cast<int>(case_args.arguments.size());
    char **option_argv = case_args.pointers.data();
    ps::require(!PetscInitialize(&option_argc, &option_argv, nullptr, nullptr), "Cannot initialize PETSc");
    case_args.apply();
    run(case_args, *data_export, rank, runtime.provided); // destroys its PETSc objects before PetscFinalize
    PetscFinalize();
    data_export->close();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "talus rank " << rank << ": " << e.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1); // also ends the programs that receive data
    return 1;
  }
}
