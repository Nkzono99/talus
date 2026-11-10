// Reproducible mesh/field measurement harness; no production solver changes.
#include "plasmasim/case.hpp"
#include "plasmasim/field.hpp"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <sys/resource.h>
int main(int argc,char **argv) {
  using namespace ps;
  PetscInitialize(&argc,&argv,nullptr,nullptr);
  int rank;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
  try {
    ps::require(argc>=3,"Usage: builtin_benchmark CASE.toml|MESH.msh generation|dielectric|conductor");
    const std::string path=argv[1],mode=argv[2];auto start=std::chrono::steady_clock::now();ps::RawMesh raw;
    if(rank==0)raw=path.size()>4&&path.substr(path.size()-4)==".msh"?ps::read_gmsh(path):ps::CaseConfig::read(path).make_mesh();
    const auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    double generation=seconds();
    if(mode=="generation") {
      if(!rank){rusage usage{};getrusage(RUSAGE_SELF,&usage);std::cout<<std::setprecision(17)<<"{\"cells\":"<<raw.cells.size()<<",\"nodes\":"<<raw.points.size()<<",\"seconds\":"<<generation<<",\"peak_rss_kib\":"<<usage.ru_maxrss<<"}\n";}
    }else {
      const bool conductor=mode=="conductor";const double radius=.2,eps=4,charge=4*ps::pi*radius;
      const ps::V3 center{.5,.5,.5};
      auto exact=[&](ps::V3 x) {x=x-center;double r=ps::norm(x);return conductor?radius/r:r<radius?-3*x[2]/(eps+2):-x[2]+(eps-1)/(eps+2)*std::pow(radius/r,3)*x[2];};
      for(auto &[f,t]:raw.faces)if(t!=30&&t!=100)t=10;
      ps::MeshOptions mesh_options;if(conductor)mesh_options.floating_tags={100};
      auto mesh=ps::distribute(std::move(raw),PETSC_COMM_WORLD,mesh_options);ps::FieldOptions options;if(conductor)options.floating={{100,charge}};
      ps::Field field(mesh,eps,[&](const ps::Node &n){return exact(n.x);},options);
      field.clear_load();field.assemble_load();field.solve();
      double error=0,reference=0,eerror=0,eref=0;
      const double a=.5854101966249685,b=.1381966011250105;
      for(std::size_t ci=0;ci<mesh.cells.size();++ci) {
        const auto &c=mesh.cells[ci];
        for(int q=0;q<4;++q){ps::V3 x{};double value=0;for(int j=0;j<4;++j){const double w=q==j?a:b;x=x+w*c.x[j];value+=w*field.potential[c.node[j]];}const double truth=exact(x);error+=c.volume/4*std::pow(value-truth,2);reference+=c.volume/4*truth*truth;}
        auto x=c.center()-center;const double r=ps::norm(x);ps::V3 e{};
        if(conductor)e=(radius/(r*r*r))*x;
        else if(r<radius)e={0,0,3/(eps+2)};
        else {const double k=(eps-1)/(eps+2)*std::pow(radius,3);e=(3*k*x[2]/std::pow(r,5))*x;e[2]+=1-k/std::pow(r,3);}
        const auto delta=field.electric[ci]-e;eerror+=c.volume*ps::dot(delta,delta);eref+=c.volume*ps::dot(e,e);
      }
      error=std::sqrt(ps::global_sum(error,mesh.comm)/ps::global_sum(reference,mesh.comm));eerror=std::sqrt(ps::global_sum(eerror,mesh.comm)/ps::global_sum(eref,mesh.comm));
      if(!rank){rusage usage{};getrusage(RUSAGE_SELF,&usage);std::cout<<std::setprecision(17)<<"{\"mode\":\""<<mode<<"\",\"cells\":"<<mesh.global_cells<<",\"potential_l2\":"<<error<<",\"electric_l2\":"<<eerror<<",\"generation_seconds\":"<<generation<<",\"total_seconds\":"<<seconds()<<",\"peak_rss_kib\":"<<usage.ru_maxrss;
        if(conductor)std::cout<<",\"potential\":"<<field.floating_potential.at(100)<<",\"capacitance\":"<<charge/field.floating_potential.at(100)<<",\"capacitance_relative_error\":"<<std::abs(1/field.floating_potential.at(100)-1);std::cout<<"}\n";}
    }
  }catch(const std::exception &e){std::cerr<<"benchmark rank "<<rank<<": "<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,2);}
  PetscFinalize();return 0;
}
