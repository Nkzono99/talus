#include "talus/case.hpp"
#include "talus/options.hpp"
#include <iostream>
int main(int argc,char **argv) {
  try {
    if(argc==2&&std::string(argv[1])=="--registry"){std::cout<<ps::option_help();return 0;}
    const bool check=argc==3&&std::string(argv[2])=="--check"; // generate the mesh as the start of a run does, and drop it
    ps::require(argc==2||argc==4||check,"Usage: talus-case CASE.toml [--check | --mesh OUT.msh]");
    auto c=ps::CaseConfig::read(argv[1]);c.require_unit_box(c.options);c.require_external_fields(c.options);
    if(check&&c.generates_mesh())c.make_mesh();
    if(argc==4){ps::require(std::string(argv[2])=="--mesh"&&c.generates_mesh(),"--mesh requires kuhn or builtin generation");ps::write_gmsh(c.make_mesh(),argv[3]);}
    std::cout<<c.json()<<'\n';return 0;
  }catch(const std::exception &e){std::cerr<<"talus-case: "<<e.what()<<'\n';return 2;}
}
