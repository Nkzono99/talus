#include "case_internal.hpp"
#include <fstream>
#include <iostream>
int main(int argc,char **argv) {
  PetscInitialize(&argc,&argv,nullptr,nullptr);
  try {
    int rank,size;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&size);
    const std::string path="builtin-rank.toml";
    if(rank==0){std::ofstream f(path);f<<"[domain]\nbox_min=[0.0,0.0,0.0]\nbox_max=[1.0,1.0,1.0]\nperiodic_axes=['x','y']\n[mesh]\nsurface_size=0.1\nbulk_size=0.18\n[[mesh.parts]]\nkind='sphere'\nname='body'\ncenter=[0.5,0.5,0.5]\nradius=0.2\n";}
    MPI_Barrier(PETSC_COMM_WORLD);auto config=ps::CaseConfig::read(path);auto raw=config.make_mesh();
    if(!rank) {
      for(bool external:{false,true}) {
        const std::string directory=external?"resolved-external":"resolved-builtin";
        config.write_resolved(directory,{{"-mesh",external?"example.msh":""},{"-mesh_state",""},{"-restart",""}},{});
        const auto resolved=toml::parse_file(directory+"/case.resolved.toml");
        ps::require(resolved["generator_used"]==(external?"external":"builtin"),"Verification failed: actual builtin generator provenance");
      }
    }
    const auto hash=ps::mesh_digest(raw);std::string all(64*size,' ');
    MPI_Allgather(hash.data(),64,MPI_CHAR,all.data(),64,MPI_CHAR,PETSC_COMM_WORLD);
    for(int i=0;i<size;++i)ps::require(all.substr(64*i,64)==hash,"Verification failed: builtin rank-dependent generation");
    auto count=raw.cells.size();if(rank)raw={};
    auto mesh=ps::distribute(std::move(raw),PETSC_COMM_WORLD,{{1,1,0}});
    ps::require(mesh.global_cells==PetscInt(count),"Verification failed: builtin distribution lost cells");
    double volume=0;for(auto &c:mesh.cells)volume+=c.volume;
    ps::require(std::abs(ps::global_sum(volume,mesh.comm)-1)<1e-12,"Verification failed: builtin periodic box volume");
    if(!rank)std::cout<<"BUILTIN_RANK_PASS ranks="<<size<<" cells="<<count<<" sha256="<<hash<<'\n';
  }catch(const std::exception &e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,2);}
  PetscFinalize();return 0;
}
