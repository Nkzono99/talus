#pragma once
#include "types.hpp"
#include <map>
#include <string>
#include <vector>
namespace ps {
struct OptionSpec {
  const char *option, *type, *defaults, *unit, *key, *physical, *section, *modes, *description;
};
const std::vector<OptionSpec> &option_registry();
const OptionSpec *find_option(const std::string &);
void registered_option(const char *);
void record_solver_options(KSP solver, PC preconditioner = nullptr); // by default that of the solver
std::string lower_case(std::string); // PETSc finds an option whatever the case of its letters
// The names of the options in the database that start with one of the prefixes, in lower case.
std::vector<std::string> given_options(const std::vector<std::string> &prefixes);
void accept_option(const std::string &name); // known, though nothing reads it: it does not stop the run
std::string option_help(const std::string &filter = "");
std::map<std::string,std::string> &observed_options();
PetscErrorCode OptionsGetInt(PetscOptions,const char *,const char *,PetscInt *,PetscBool *);
PetscErrorCode OptionsGetReal(PetscOptions,const char *,const char *,PetscReal *,PetscBool *);
PetscErrorCode OptionsGetBool(PetscOptions,const char *,const char *,PetscBool *,PetscBool *);
PetscErrorCode OptionsGetString(PetscOptions,const char *,const char *,char *,std::size_t,PetscBool *);
PetscErrorCode OptionsGetIntArray(PetscOptions,const char *,const char *,PetscInt *,PetscInt *,PetscBool *);
PetscErrorCode OptionsGetRealArray(PetscOptions,const char *,const char *,PetscReal *,PetscInt *,PetscBool *);
PetscErrorCode OptionsHasName(PetscOptions,const char *,const char *,PetscBool *);
}
