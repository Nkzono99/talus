#include "case_internal.hpp"
#include "run_options.hpp"
#include "simulation.hpp"
#include "talus/floating_verification.hpp"
#include "talus/output.hpp"

namespace ps {
namespace {
// Verification modes build several solver objects later. Register the options of the backends
// they use now, including nested PC options, so that unknown options stop before the checks.
void audit_solver_options(bool allow_unused, bool regular, bool exterior) {
  int size;
  MPI_Comm_size(PETSC_COMM_WORLD, &size);
  int n = 2;
  while (6 * n * n * n < size) n += 2;
  for (bool open : {false, true}) {
    if (open ? !exterior : !regular) continue;
    auto mesh = distribute_slab(n, 0, 1, false, PETSC_COMM_WORLD, {}, open);
    FieldOptions options;
    options.free_space = open;
    Field field(mesh, 1, {}, options);
    field.setup_solver();
  }
  validate_unused_options(allow_unused);
}
} // namespace

bool run_verification_mode(bool allow_unused) {
  const MPI_Comm comm = PETSC_COMM_WORLD;
  const auto directory = [](const char *value) { return string_option("-verify_directory", value); };
  const auto audit = [&](bool regular, bool exterior) { audit_solver_options(allow_unused, regular, exterior); };
  if (flag_option("-verify_case")) {
    validate_unused_options(allow_unused);
    verify_case(comm);
  } else if (flag_option("-verify_physics")) {
    audit(true, false);
    verify_physics(comm);
  } else if (flag_option("-verify_reservoirs")) {
    const auto output = directory("runs/reservoir-verification");
    audit(true, false);
    verify_reservoirs(comm, output);
  } else if (flag_option("-verify_sheath")) {
    const auto output = directory("runs/sheath-verification");
    audit(true, false);
    verify_sheath(comm, output);
  } else if (flag_option("-verify_floating")) {
    const auto output = directory("runs/floating-verification");
    audit(true, true);
    verify_floating(comm, output);
  } else if (flag_option("-verify_shadowing")) {
    validate_unused_options(allow_unused);
    verify_shadowing(comm);
  } else if (flag_option("-verify_defects")) {
    audit(true, true);
    verify_defects(comm);
    validate_unused_options(allow_unused);
  } else if (flag_option("-verify_extensions")) {
    const auto output = directory("runs/extensions");
    audit(true, true);
    verify_extensions(comm, output);
  } else if (flag_option("-verify_conduction")) {
    const auto output = directory("runs/conduction");
    audit(true, true);
    verify_conduction(comm, output);
  } else if (flag_option("-verify_external")) {
    audit(true, true);
    verify_external(comm);
  } else if (flag_option("-verify_hybrid")) {
    audit(false, true);
    verify_hybrid(comm);
  } else if (flag_option("-verify_exterior_dielectric")) {
    const auto coarse = string_option("-coarse_mesh", ""), fine = string_option("-fine_mesh", "");
    audit(false, true);
    verify_exterior_dielectric(comm, coarse, fine);
  } else if (flag_option("-verify_io")) {
    const auto output = directory("runs/io");
    audit(true, false);
    verify_state_io(comm, output);
  } else if (flag_option("-verify_averages")) {
    const auto output = directory("runs/averages");
    audit(true, false);
    verify_averages(comm, output);
  } else if (flag_option("-verify_weights")) {
    const auto output = directory("runs/weights");
    audit(true, false);
    verify_weights(comm, output);
  } else if (flag_option("-verify")) {
    directory("runs/verification");
    const bool balance_only = flag_option("-verify_balance_only"), plasma_only = flag_option("-verify_plasma_only");
    require(allow_unused || !(balance_only && plasma_only),
            "-verify_balance_only ignores -verify_plasma_only; select one verification mode");
    audit(true, false);
    verify(comm);
  } else
    return false;
  return true;
}
} // namespace ps
