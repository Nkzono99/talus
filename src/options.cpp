#include "talus/options.hpp"
#include <algorithm>
#include <cctype>
#include <sstream>
#include <regex>

namespace ps {
const std::vector<OptionSpec> &option_registry() {
  static const std::vector<OptionSpec> table = {
#define PS_OPTION(...) {__VA_ARGS__},
#include "talus/options.def"
#undef PS_OPTION
  };
  return table;
}
const OptionSpec *find_option(const std::string &name) {
  for (const auto &row : option_registry()) if(name==row.option)return &row;
  for (const auto &row : option_registry()) {
    std::string pattern = row.option;
    auto pos = pattern.find("<i>");
    if (pos == std::string::npos) pos = pattern.find("<tag>");
    if (pos != std::string::npos) {
      const auto end = pattern.find('>', pos);
      const auto pre = pattern.substr(0,pos), post = pattern.substr(end+1);
      if (name.size() > pre.size()+post.size() && name.rfind(pre,0)==0 &&
          name.compare(name.size()-post.size(),post.size(),post)==0) {
        const auto index=name.substr(pre.size(),name.size()-pre.size()-post.size());
        if (index.find_first_not_of("0123456789")==std::string::npos) return &row;
      }
    }
    // PETSc's nested KSP prefixes are selected by PETSc, not case syntax.
    const std::string suffix="ksp_initial_guess_nonzero";
    if (pattern == "-<prefix>ksp_initial_guess_nonzero" && name.size()>suffix.size() &&
        name.compare(name.size()-suffix.size(),suffix.size(),suffix)==0) return &row;
  }
  return nullptr;
}
void registered_option(const char *name) {
  require(find_option(name)!=nullptr, std::string("Unregistered option getter: ")+name);
}
std::string lower_case(std::string text) {
  for (char &c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return text;
}
std::vector<std::string> given_options(const std::vector<std::string> &prefixes) {
  char *all = nullptr;
  PS_PETSC(PetscOptionsGetAll(nullptr, &all));
  std::istringstream input(all ? all : "");
  PS_PETSC(PetscFree(all));
  std::vector<std::string> names;
  for (std::string word; input >> word;) {
    word = lower_case(word);
    if (std::any_of(prefixes.begin(), prefixes.end(), [&](const auto &prefix) { return word.rfind(prefix, 0) == 0; }))
      names.push_back(word);
  }
  return names;
}
void accept_option(const std::string &name) {
  PetscBool given;
  PS_PETSC(PetscOptionsHasName(nullptr, nullptr, name.c_str(), &given));
}
std::string option_help(const std::string &filter) {
  std::ostringstream out;
  out << "talus [case.toml | -case case.toml] [-o OUTPUT] [PETSc options]\n"
         "Precedence: defaults < case TOML < -options_file < command line\n";
  std::vector<std::string> sections;
  for(const auto &row:option_registry())
    if(std::find(sections.begin(),sections.end(),row.section)==sections.end())sections.emplace_back(row.section);
  for(const auto &section:sections) {
    bool heading=false;
    for (const auto &row : option_registry()) {
      if (std::string(row.option).empty() || section!=row.section) continue;
      const auto line=std::string(row.option)+" | "+row.key+" | "+row.physical+" | "+row.description;
      if (!filter.empty() && line.find(filter)==std::string::npos && std::string(row.section).find(filter)==std::string::npos) continue;
      if (!heading) {heading=true;out << '\n' << section << ":\n";}
      out << line << "\n  type=" << row.type << " default=" << row.defaults << " unit=" << row.unit << " modes=" << row.modes << '\n';
    }
  }
  return out.str();
}
}
namespace ps {
std::map<std::string,std::string> &observed_options() {static std::map<std::string,std::string> values;return values;}
namespace {
template<class T> void remember(const char *key,const T *values,std::size_t count) {
  std::ostringstream out;out.precision(17);for(std::size_t i=0;i<count;++i)out<<(i?",":"")<<values[i];observed_options()[key]=out.str();
}
}
#define SCALAR_GETTER(Name,Type) \
PetscErrorCode OptionsGet##Name(PetscOptions db,const char *prefix,const char *key,Type *value,PetscBool *set) { \
 registered_option(key);auto error=PetscOptionsGet##Name(db,prefix,key,value,set);if(!error)remember(key,value,1);return error; }
SCALAR_GETTER(Int,PetscInt)
SCALAR_GETTER(Real,PetscReal)
SCALAR_GETTER(Bool,PetscBool)
#undef SCALAR_GETTER
#define ARRAY_GETTER(Name,Type) \
PetscErrorCode OptionsGet##Name##Array(PetscOptions db,const char *prefix,const char *key,Type *value,PetscInt *count,PetscBool *set) { \
 registered_option(key);PetscBool present=PETSC_FALSE;auto error=PetscOptionsGet##Name##Array(db,prefix,key,value,count,&present);if(set)*set=present;if(!error&&present)remember(key,value,*count);return error; }
ARRAY_GETTER(Int,PetscInt)
ARRAY_GETTER(Real,PetscReal)
#undef ARRAY_GETTER
PetscErrorCode OptionsGetString(PetscOptions db,const char *prefix,const char *key,char *value,std::size_t count,PetscBool *set) {
 registered_option(key);PetscBool present=PETSC_FALSE;auto error=PetscOptionsGetString(db,prefix,key,value,count,&present);if(set)*set=present;if(!error&&present)observed_options()[key]=value;return error;
}
PetscErrorCode OptionsHasName(PetscOptions db,const char *prefix,const char *key,PetscBool *set) {registered_option(key);return PetscOptionsHasName(db,prefix,key,set);}
void record_solver_options(KSP solver, PC preconditioner) {
  const char *prefix=nullptr,*type=nullptr;PS_PETSC(KSPGetOptionsPrefix(solver,&prefix));
  const std::string p="-"+std::string(prefix?prefix:"");
  PS_PETSC(KSPGetType(solver,&type));observed_options()[p+"ksp_type"]=type;
  PC pc=preconditioner;if(!pc)PS_PETSC(KSPGetPC(solver,&pc));PS_PETSC(PCGetType(pc,&type));observed_options()[p+"pc_type"]=type;
  PetscReal rtol,atol,dtol;PetscInt maxit;PS_PETSC(KSPGetTolerances(solver,&rtol,&atol,&dtol,&maxit));
  remember((p+"ksp_rtol").c_str(),&rtol,1);remember((p+"ksp_atol").c_str(),&atol,1);remember((p+"ksp_max_it").c_str(),&maxit,1);
  PetscBool guess;PS_PETSC(KSPGetInitialGuessNonzero(solver,&guess));remember((p+"ksp_initial_guess_nonzero").c_str(),&guess,1);
}

}
