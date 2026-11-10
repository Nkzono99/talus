#include "plasmasim/case.hpp"
#include "plasmasim/options.hpp"
#include <iostream>
int main(int argc,char **argv) {
  try {
    if(argc==2&&std::string(argv[1])=="--registry"){std::cout<<ps::option_help();return 0;}
    ps::require(argc==2||argc==4,"Usage: plasmasim-case CASE.toml [--mesh OUT.msh]");
    auto c=ps::CaseConfig::read(argv[1]);
    if(argc==4){ps::require(std::string(argv[2])=="--mesh"&&c.generates_mesh(),"--mesh requires kuhn or builtin generation");ps::write_gmsh(c.make_mesh(),argv[3]);}
    std::cout<<c.json()<<'\n';return 0;
  }catch(const std::exception &e){std::cerr<<"plasmasim-case: "<<e.what()<<'\n';return 2;}
}
