#include "plasmasim/case.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
namespace ps {
void verify_case(MPI_Comm comm) {
  int rank;MPI_Comm_rank(comm,&rank);
  const std::string directory="case-verification";
  if(rank==0)std::filesystem::create_directories(directory);MPI_Barrier(comm);
  const auto path=directory+"/case.toml",opts=directory+"/tuning.opts";
  const std::string input="[normalization]\nnumber_density_cm3=5.0\ntemperature_ev=10.0\n[run]\ndt_s=1e-7\nsteps=4\n[mesh]\nn=2\n[[particles.species]]\nname='e'\n[particles.species.distribution]\nnumber_density_cm3=2.5\ntemperature_ev=[10.0,20.0,30.0]\ndrift_velocity_m_s=[100.0,200.0,300.0]\n[particles.species.inflow]\nsurfaces=['top']\n[[particles.species]]\nname='p'\ncharge_e=1.0\nmass_amu=1.0\n[particles.species.distribution]\nnumber_density_cm3=2.5\n[solver]\nksp_rtol=1e-8\n[solver.petsc]\nksp_max_it=123\n";
  const auto write=[&](const std::string &text){if(rank==0){std::ofstream f(path);f<<text;}MPI_Barrier(comm);};
  write(input);
  auto c=CaseConfig::read(path);
  require(std::abs(std::stod(c.options.at("-dt"))-1e-7/std::sqrt(8.8541878128e-12*9.1093837015e-31/(5e6*1.602176634e-19*1.602176634e-19)))<1e-14,"Verification failed: case time unit factor");
  require(c.options.at("-species_0_inflow_tags")=="11","Verification failed: named surface tag mapping");
  require(std::stod(c.options.at("-species_0_density"))==.5,"Verification failed: density unit factor");
  require(c.options.at("-species_0_temperature")=="1,2,3","Verification failed: anisotropic temperature unit factor");
  // Reviewer checks: the amu conversion and the [solver.petsc] passthrough had no assertion.
  require(std::abs(std::stod(c.options.at("-species_1_mass"))/(1.66053906660e-27/9.1093837015e-31)-1)<1e-12,"Verification failed: amu mass unit factor");
  require(c.options.count("-ksp_max_it")&&c.options.at("-ksp_max_it")=="123","Verification failed: solver.petsc passthrough");
  write(input+"\n[unknown]\nmisspelled=1\n");bool rejected=false;
  try{CaseConfig::read(path);}catch(const std::exception &){rejected=true;}
  require(rejected,"Verification failed: unknown case key accepted");write(input);
  if(rank==0){std::ofstream f(opts);f<<"-steps 7\n-ksp_rtol 1e-6\n";}MPI_Barrier(comm);
  for(bool file_first:{true,false}) {
    PS_PETSC(PetscOptionsClear(nullptr));
    std::vector<std::string> words={"plasmasim","-case",path};
    for(auto &w:file_first?std::vector<std::string>{"-options_file",opts,"-steps","9"}:std::vector<std::string>{"-steps","9","-options_file",opts})words.push_back(w);
    std::vector<char*> argv;for(auto &w:words)argv.push_back(w.data());
    CaseArguments args(words.size(),argv.data());args.apply();
    require(args.config.options.at("-steps")=="9"&&args.config.options.at("-ksp_rtol")=="1e-6","Verification failed: case precedence");
    require(args.origins.at("-steps")=="command line","Verification failed: case provenance");
  }
  PS_PETSC(PetscOptionsClear(nullptr));
  if(rank==0)std::cout<<"CASE VERIFICATIONS PASSED\n";
}
}
