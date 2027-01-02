#include "case_internal.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <openssl/sha.h>
namespace ps {
namespace {
double get(const toml::table &t,const std::string &k,double fallback) {return t[k].value_or(fallback);}
template<class Node> std::vector<double> vec(const toml::node_view<Node> &n,std::vector<double> fallback) {
  if(!n)return fallback;std::vector<double> r;require(n.is_array(),"Expected coordinate array");
  for(const auto &v:*n.as_array()){auto x=v.template value<double>();require(x&&is_finite(*x),"Expected finite coordinate");r.push_back(*x);}return r;
}
std::vector<double> uniform(double start,double end,double step,std::size_t max) {
  auto count=(end-start)/step;require(is_finite(count)&&count>0&&count<=double(max)&&std::abs(count-std::round(count))<=1e-8+1e-10*std::abs(count),"Kuhn extent must be an integer multiple of mesh.dx");
  auto n=static_cast<std::size_t>(std::round(count));std::vector<double> r(n+1);
  // Same ordering and endpoint as numpy.linspace, including the divided step.
  auto h=(end-start)/double(n);for(std::size_t i=0;i<n;++i)r[i]=start+double(i)*h;r[n]=end;return r;
}
std::vector<double> graded(double start,double end,double small,double large,double ratio,std::size_t max) {
  std::vector<double> r{start};double step=small,sign=end>start?1:-1;
  while(std::abs(end-r.back())>1e-12*std::max({1.,std::abs(start),std::abs(end)})) {
    require(r.size()<max,"Kuhn layers exceed max_tets");step=std::min(step,large);
    if(std::abs(end-r.back())<1.5*step){r.push_back(end);break;}
    r.push_back(r.back()+sign*step);step*=ratio;
  }return r;
}
bool on_node(const std::vector<double> &v,double x) {return std::any_of(v.begin(),v.end(),[x](double y){return std::abs(x-y)<=1e-9*std::max(1.,std::abs(x));});}
}
void validate_case_geometry(CaseConfig &c) {
  auto &scene=c.data->scene;auto &d=*scene["domain"].as_table();auto &m=*scene["mesh"].as_table();
  auto lo=vec(d["box_min"],{0,0,0}),hi=vec(d["box_max"],{1,1,1});
  require(lo.size()==3&&hi.size()==3,"domain box_min/box_max require three coordinates");
  for(int i=0;i<3;++i)require(hi[i]>lo[i],"domain.box_max must exceed box_min");
  auto boundary=d["boundary"].value_or(std::string("electrodes"));require(boundary=="electrodes"||boundary=="open","domain.boundary must be electrodes/open");
  const auto boundaries=m["boundaries"];
  c.surfaces={{boundaries["bottom"].value_or(std::string("bottom")),boundary=="open"?50:10},
              {boundaries["top"].value_or(std::string("top")),boundary=="open"?50:11},
              {boundaries["sides"].value_or(std::string("sides")),boundary=="open"?50:20}};
  for(const auto *side:{"bottom","top","sides"}) {
    const auto name=boundaries[side].value_or(std::string(side));
    const auto model=m["boundary_models"][side].value_or(std::string{});
    require(model.empty()||model=="fixed"||model=="wall"||model=="open","boundary_models must be fixed/wall/open");
    require(model!="fixed"||std::string(side)!="sides","boundary_models.sides must be wall/open: a fixed potential belongs to the bottom and the top");
    if(!model.empty())c.surfaces[name]=model=="open"?50:model=="wall"?20:std::string(side)=="bottom"?10:11;
  }
  require(c.surfaces.size()==3,"Boundary surface names must be unique");
  bool plate=false,profile=false,terrain=false,bodies=false,slab=false,ground=false,gmsh=false,features=false,explicit_builtin=false;
  auto parts=m["parts"].as_array();require(!m.contains("parts")||parts,"mesh.parts must be an array of tables");
  std::set<std::string> names;
  int conductor=100;
  std::map<std::string,std::pair<int,std::string>> joined; // body -> tag, surface_model and material shared by its parts
  if(parts)for(std::size_t i=0;i<parts->size();++i) {
    auto p=(*parts)[i].as_table();require(p,"mesh.parts must contain tables");
    auto name=(*p)["name"].value_or("part"+std::to_string(i));require(!name.empty()&&name.find('.')==std::string::npos&&names.insert(name).second&&!c.surfaces.count(name),"Part names must be unique and contain no dots");
    p->insert_or_assign("name",name);
    auto kind=(*p)["kind"].value_or(std::string{});
    const std::set<std::string> kinds{"slab","ground","rectangular_pit","trench","step","crater","cylindrical_pit","boulder","obj","sphere","ellipsoid","cylinder","tube","box","plate"};
    require(kinds.count(kind),"Unknown mesh part kind: "+kind);
    const bool feature=kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="crater"||kind=="cylindrical_pit"||kind=="boulder";
    features=features||feature||kind=="obj";
    ground=ground||kind=="ground";terrain=terrain||kind=="ground"||feature;slab=slab||kind=="slab";
    const bool solid=kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="tube"||kind=="box"||kind=="plate";
    bodies=bodies||solid;
    auto generator=(*p)["generator"].value_or(std::string("auto"));
    require(generator=="auto"||generator=="gmsh"||generator=="builtin","part.generator must be auto/gmsh/builtin");
    if(generator=="gmsh")gmsh=true;
    const bool supported=kind=="ground"||kind=="slab"||kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="box";
    explicit_builtin=explicit_builtin||generator=="builtin";
    require(generator!="builtin"||supported,"builtin generator is not available for "+kind+"; select auto or gmsh");
    if(!supported||get(*p,"rim_radius",0)>0)gmsh=true;
    auto model=(*p)["surface_model"].value_or(std::string("insulator"));
    require(model=="insulator"||model=="conductor"||model=="wall","surface_model must be insulator/conductor/wall");
    require(!((kind=="slab")&&model!="insulator"),"slab surface_model must be insulator");
    if(auto body=(*p)["body"].value<std::string>()) {
      require(solid,name+": body joins sphere, ellipsoid, cylinder, tube, box and plate parts");
      require(!body->empty()&&body->find('.')==std::string::npos,name+": body must be a name without dots");
      std::ostringstream law;law<<model<<std::setprecision(17);for(const auto *key:material_keys)law<<' '<<get(*p,key,-1);
      auto found=joined.find(*body);
      if(found==joined.end())found=joined.emplace(*body,std::make_pair(model=="conductor"?conductor++:model=="wall"?20:30,law.str())).first;
      require(found->second.second==law.str(),name+": parts of body "+*body+" need the same surface_model, epsilon_r and conductivities");
      c.surfaces[name]=found->second.first;gmsh=true;require(generator!="builtin",name+": body requires gmsh");
    } else if(kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="crater"||kind=="cylindrical_pit")c.surfaces[name]=20; // set below
    else c.surfaces[name]=model=="conductor"?conductor++:model=="wall"?20:30;
    for(auto key:{"radius","depth","surface_size","rim_width","rim_height","rim_radius","contact_depth","hole_radius"})if(p->contains(key))require(get(*p,key,0)>=0,"Part dimensions must be nonnegative");
    for(auto key:{"radius","inner_radius","thickness","waist"})if(p->contains(key))require(get(*p,key,0)>0,std::string(key)+" must be positive");
    auto need=[&](const std::string &key){require(p->contains(key),kind+": missing "+key);};
    if(kind=="sphere"||kind=="cylinder"||kind=="tube"||kind=="crater"||kind=="cylindrical_pit")need("radius");
    if(kind=="cylinder"||kind=="tube"||kind=="step")need("height");
    if(kind=="tube"){need("inner_radius");require(get(*p,"inner_radius",0)<get(*p,"radius",0),name+": inner_radius must be smaller than radius");}
    if(kind=="plate") {
      need("thickness");const auto axis=(*p)["axis"].value_or(std::string("z"));
      require(axis=="x"||axis=="y"||axis=="z",name+": axis must be x, y or z");require(!p->contains("rotation"),name+": a plate spans the box and cannot rotate");plate=true;
    }
    if(p->contains("waist")){require(kind=="rectangular_pit"||kind=="trench"||kind=="cylindrical_pit",name+": waist belongs to a pit or trench");require(!p->contains("rim_radius"),name+": waist and rim_radius cannot be combined");gmsh=true;require(generator!="builtin",name+": waist requires gmsh");}
    if(p->contains("profile_x")||p->contains("profile_z")) {
      require(kind=="ground",name+": profile_x/profile_z belong to the ground part");need("profile_x");need("profile_z");
      const auto axis=(*p)["profile_axis"].value_or(std::string("x"));require(axis=="x"||axis=="y",name+": profile_axis must be x or y");
      const int a=axis=="y";const auto x=vec((*p)["profile_x"],{}),z=vec((*p)["profile_z"],{});const double tol=1e-9*(hi[a]-lo[a]);
      require(x.size()==z.size()&&x.size()>=2,name+": profile_x and profile_z need the same number (>=2) of points");
      require(std::abs(x.front()-lo[a])<=tol&&std::abs(x.back()-hi[a])<=tol,name+": the profile must run from one side of the box to the other");
      for(std::size_t j=0;j<x.size();++j) {require(z[j]>lo[2]&&z[j]<hi[2],name+": profile_z must stay inside the box");require(j==0||x[j]>x[j-1]||(x[j]==x[j-1]&&z[j]!=z[j-1]),name+": profile_x must not decrease");}
      bool wraps=false;if(auto axes=d["periodic_axes"].as_array())for(auto &v:*axes)wraps=wraps||v.value_or(std::string{})==axis;
      require(!wraps||std::abs(z.front()-z.back())<=tol,name+": a periodic profile must start and end at the same height");
      profile=gmsh=true;require(generator!="builtin",name+": a ground profile requires gmsh");
    }
    if(kind=="rectangular_pit"||kind=="trench"||kind=="crater"||kind=="cylindrical_pit")need("depth");
    if(kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="box")need("size");
    if(kind=="ellipsoid")need("radii");if(kind=="obj")need("path");
    if(kind=="boulder")require(p->contains("radius")!=p->contains("radii"),"boulder: choose radius or radii");
    for(auto key:{"size","radii"})if(p->contains(key)){auto v=vec((*p)[key],{});require(v.size()==(feature&&kind!="boulder"?2:3),kind+": invalid dimension count");for(double x:v)require(x>0,"size/radii must be positive");}
    if(kind!="slab"&&kind!="ground") {auto center=vec((*p)["center"],{});require(center.size()==(feature?2:kind=="obj"?center.size():3)&&center.size()>=2&&center.size()<=3,"part.center requires 2 terrain or 3 body coordinates");}
  }
  if(parts)for(auto &node:*parts) {
    const auto &p=*node.as_table();const auto kind=p["kind"].value_or(std::string{});
    if(kind!="rectangular_pit"&&kind!="trench"&&kind!="step"&&kind!="crater"&&kind!="cylindrical_pit")continue;
    const auto center=vec(p["center"],{}),size=vec(p["size"],{});const double wide=std::max(1.,get(p,"waist",1)),round=get(p,"radius",0)*wide+get(p,"rim_width",0)+get(p,"rim_radius",0);
    for(int a=0;a<2;++a){const double half=size.empty()?round:size[a]/2*wide+get(p,"rim_radius",0);require(center[a]-half>lo[a]&&center[a]+half<hi[a],p["name"].value_or(std::string{})+": "+kind+" must lie strictly inside the box; for a shape that crosses it use profile_x/profile_z of the ground part");}
  }
  // Dielectrics with a permittivity or conductivity of their own get volume tags 3, 4, ... in the
  // order the distinct materials appear; the others stay at tag 2 (the values of [fields]).
  auto &materials=c.data->materials;
  if(parts)for(auto &node:*parts) {
    auto &p=*node.as_table();
    const auto name=p["name"].value_or(std::string{}),kind=p["kind"].value_or(std::string{});
    std::array<double,3> material;material.fill(std::numeric_limits<double>::quiet_NaN());
    for(int k=0;k<3;++k) {
      const std::string key=material_keys[k];if(!p.contains(key))continue;
      const double value=material[k]=get(p,key,-1);
      require(is_finite(value)&&(k==0?value>0:value>=0),name+": "+key+(k==0?" must be positive":" must be nonnegative"));
      require(p["surface_model"].value_or(std::string("insulator"))=="insulator",name+": "+key+" requires surface_model insulator");
      require(kind=="ground"||kind=="boulder"||kind=="obj"||kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="tube"||kind=="box"||kind=="plate",
              name+": "+kind+" shapes the ground; set "+key+" on the ground part"+(kind=="slab"?" or fields."+key:""));
    }
    const auto unset=[](double x){return !is_finite(x);};
    if(std::all_of(material.begin(),material.end(),unset))continue;
    auto found=std::find_if(materials.begin(),materials.end(),[&](const auto &m) {
      for(int k=0;k<3;++k)if(unset(m[k])!=unset(material[k])||(!unset(m[k])&&m[k]!=material[k]))return false;return true;});
    if(found==materials.end())found=materials.insert(materials.end(),material);
    p.insert_or_assign("volume_tag",3+static_cast<int>(found-materials.begin()));
  }
  if(ground&&parts) {
    std::string ground_name;
    for(auto &p:*parts)if((*p.as_table())["kind"]=="ground") {require(ground_name.empty(),"Only one ground part is supported");ground_name=(*p.as_table())["name"].value_or(std::string{});}
    for(auto &p:*parts) {
      const auto kind=(*p.as_table())["kind"].value_or(std::string{});
      if(kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="crater"||kind=="cylindrical_pit")
        c.surfaces[(*p.as_table())["name"].value_or(std::string{})]=c.surfaces.at(ground_name);
    }
  }
  require(!(slab&&(terrain||bodies||parts->size()>1)),"slab must be the only mesh part");
  require(!terrain||ground,"Terrain features require a ground part");
  require(!profile||!features,"A ground profile cannot be combined with pits, steps, craters or boulders");
  // Pits, steps and craters are part of the ground and share its surface.
  if(ground)for(auto &node:*parts) {
    const auto &p=*node.as_table();const auto kind=p["kind"].value_or(std::string{}),name=p["name"].value_or(std::string{});
    if(kind!="rectangular_pit"&&kind!="trench"&&kind!="step"&&kind!="crater"&&kind!="cylindrical_pit")continue;
    const auto base=std::find_if(parts->begin(),parts->end(),[](const toml::node &q){return (*q.as_table())["kind"]=="ground";});
    const auto model=(*base->as_table())["surface_model"].value_or(std::string("insulator"));
    require(p["surface_model"].value_or(model)==model,name+": a "+kind+" is part of the ground; write surface_model on the ground part");
    c.surfaces[name]=c.surfaces.at((*base->as_table())["name"].value_or(std::string{}));
  }
  for(const auto &[body,row]:joined) {require(!c.surfaces.count(body),"body "+body+" has the name of a part or boundary");c.surfaces[body]=row.first;}
  if(auto axes=d["periodic_axes"].as_array())for(auto &v:*axes)require(!plate||v.value_or(std::string{})!="z","A plate cannot be combined with a periodic z axis");
  auto sizing=m["sizing"].value_or(std::string(m.contains("surface_size")||m.contains("bulk_size")||m.contains("dx")?"manual":"auto"));
  require(sizing=="auto"||sizing=="manual","mesh.sizing must be auto or manual");
  require(is_finite(get(m,"refine",1))&&get(m,"refine",1)>0,"mesh.refine must be positive");
  require(sizing=="auto"||!m.contains("refine"),"mesh.refine scales automatic sizes; use mesh.sizing = \"auto\"");
  require(is_finite(get(m,"field_error",0))&&get(m,"field_error",0)>=0&&get(m,"field_error",0)<1,"mesh.field_error must be in [0,1)");
  require(sizing=="auto"||get(m,"field_error",0)==0,"mesh.field_error refines automatic sizes; use mesh.sizing = \"auto\"");
  auto mode=m["mode"].value_or(std::string("auto"));
  require(mode=="auto"||mode=="slab"||mode=="kuhn"||mode=="gmsh","mesh.mode must be auto/slab/kuhn/gmsh");
  // The size of the ground is the common one in every generator; other parts keep what they had.
  if(sizing=="manual"&&parts)for(auto &node:*parts)if(const auto &p=*node.as_table();p["kind"]=="ground"&&p.contains("surface_size")) {
    const double own=get(p,"surface_size",0),common=get(m,"surface_size",.08*std::min(hi[0]-lo[0],hi[1]-lo[1]));
    for(auto &other:*parts)if(auto &q=*other.as_table();q["kind"]!="ground"&&!q.contains("surface_size"))q.insert("surface_size",common);
    m.insert_or_assign("surface_size",own);
    break;
  }
  const bool automatic=mode=="auto";
  if(mode=="auto")mode=gmsh||(bodies&&features)?"gmsh":bodies?"builtin":terrain?"kuhn":"slab";
  // Only the Gmsh generator meshes again until the error of the field is small enough.
  const bool controlled=get(m,"field_error",0)>0&&(mode=="builtin"||mode=="kuhn");
  require(!controlled||automatic,"mesh.field_error requires mesh.mode auto or gmsh");
  require(!controlled||!m.contains("dx"),"mesh.field_error makes the mesh with Gmsh, which does not use mesh.dx");
  require(get(m,"field_error",0)==0||mode!="slab","mesh.field_error requires parts to mesh; the slab has none");
  if(controlled)mode="gmsh";
  require(!explicit_builtin||mode!="gmsh","Explicit builtin part conflicts with gmsh scene; use generator=auto for fallback");
  c.generator_reason=!automatic?"explicit mesh.mode":controlled?"mesh.field_error requires gmsh":gmsh?"part requests gmsh or has unsupported curved/imported geometry":bodies&&features?"terrain features with bodies require gmsh":bodies?"simple bodies with optional flat ground supported by builtin":terrain?"rectangular terrain supported by Kuhn":"slab/default scene";
  require(mode!="kuhn"||(!gmsh&&!bodies&&ground),"Kuhn supports ground, rectangular_pit/trench/step without curved geometry");
  require(mode!="slab"||(!parts||parts->empty()||slab),"slab mode requires a slab part");
  c.mesh_mode=mode;
  if(mode=="slab"&&!parts)c.surfaces["interface"]=30;
  if(terrain)require(lo[2]<0&&hi[2]>0,"Terrain requires box_min.z < 0 < box_max.z");
  const auto span=std::min(hi[0]-lo[0],hi[1]-lo[1]);
  auto surface=get(m,"surface_size",.08*span),bulk=get(m,"bulk_size",.25*span),dx=get(m,"dx",surface);
  require(surface>0&&bulk>=surface,"require 0 < surface_size <= bulk_size");
  require(dx>0&&(mode!="kuhn"||dx<=bulk),"mesh.dx must be positive and <= bulk_size in kuhn mode");
  require(get(m,"distance_min",0)>=0&&get(m,"distance_max",.4*span)>get(m,"distance_min",0),"mesh distance range is invalid");
  require(get(m,"fine_height",0)>=0&&get(m,"fine_height",0)<hi[2],"mesh.fine_height must be below box_max.z");
  for(auto key:{"growth","solid_growth"})require(get(m,key,1.1)>=1&&get(m,key,1.1)<=2,"mesh growth must be in [1,2]");
  require(get(m,"max_tets",5000000)>=6,"mesh.max_tets must be >=6");
}
// Sizes that mesh.sizing = "auto" fills in: h(d) = min(bulk, h_surface + slope * d) at the distance d from any surface, in the plasma and in
// the dielectric alike. The surface size resolves the local Debye length and the shape of each part; docs/geometry.md gives the measured errors.
void automatic_sizes(CaseConfig &c) {
  auto &scene=c.data->scene;const auto &d=*scene["domain"].as_table();auto &m=*scene["mesh"].as_table();
  if(m["sizing"].value_or(std::string(m.contains("surface_size")||m.contains("bulk_size")||m.contains("dx")?"manual":"auto"))!="auto"||c.mesh_mode=="slab"||!m["parts"].as_array())return;
  constexpr double per_debye=4,per_pit=10,per_radius=8,tet=.2; // tet: mean volume of a Gmsh tetrahedron in units of the size^3
  const auto lo=vec(d["box_min"],{0,0,0}),hi=vec(d["box_max"],{1,1,1});const double span=std::min(hi[0]-lo[0],hi[1]-lo[1]),pi=std::acos(-1.),none=std::numeric_limits<double>::infinity();
  const auto option=[&](const std::string &key,double fallback){auto it=c.options.find(key);return it==c.options.end()?fallback:std::stod(it->second);};
  const auto option3=[&](const std::string &key,std::array<double,3> r){auto it=c.options.find(key);if(it!=c.options.end()){std::istringstream in(it->second);std::string word;for(double &x:r)if(std::getline(in,word,','))x=std::stod(word);}return r;};
  // Bulk plasma. Drift energy counts, so that a supersonic beam does not set the length.
  const int count=static_cast<int>(option("-nspecies",2));double inverse2=0,electron_flux=0;std::vector<double> mass;
  for(int i=0;i<count;++i) {
    const auto key="-species_"+std::to_string(i)+"_";const double q=option(key+"charge",i?1:-1);mass.push_back(option(key+"mass",i?option("-ion_mass",1836):1));
    const double t=i?option("-ion_temperature",.1):1,initial=option(key+"density",i<2?option("-density",1):0),inflow=option(key+"inflow_density",0);
    auto temperature=option3(key+"temperature",{t,t,t}),drift=option3(key+"drift",{0,0,0});
    if(inflow>initial){temperature=option3(key+"inflow_temperature",temperature);drift=option3(key+"inflow_drift",drift);}
    const double n=std::max(initial,inflow),energy=(temperature[0]+temperature[1]+temperature[2])/3+mass[i]*(drift[0]*drift[0]+drift[1]*drift[1]+drift[2]*drift[2]);
    if(n>0&&energy>0){inverse2+=n*q*q/energy;if(q<0)electron_flux=std::max(electron_flux,n*std::sqrt(energy/(2*pi*mass[i])));}
  }
  const double debye=inverse2>0?1/std::sqrt(inverse2):none;
  // Emission: a half-Maxwellian of flux F and temperature T that leaves and comes back has the density 2 F / <v>, <v> = sqrt(2 T / (pi m)).
  const auto emitted=[&](int tag) {
    const auto key="-surface_"+std::to_string(tag)+"_";const int species=static_cast<int>(option(key+"emitted_species",-1));double length=none;
    const double me=species>=0&&species<count?mass[species]:1;
    const auto add=[&](double flux,double t){if(flux>0&&t>0)length=std::min(length,std::sqrt(t/(2*flux/std::sqrt(2*t/(pi*me)))));};
    add(option(key+"photo_flux",0),option(key+"photo_temperature",1));add(option(key+"thermal_flux",0),option(key+"thermal_temperature",1));
    add(option(key+"yield_max",0)*electron_flux,option(key+"secondary_temperature",1));return length;
  };
  // The octree of the builtin generator halves its cells, so they are finer than asked for. Without a ground and without emitted particles,
  // whose sheath needs the slow growth, twice the slope gives the same error with half the tetrahedra.
  const bool octree=c.mesh_mode=="builtin";bool sheaths=false;
  for(auto &node:*m["parts"].as_array()){const auto &p=*node.as_table();sheaths=sheaths||p["kind"]=="ground"||is_finite(emitted(c.surfaces.at(p["name"].value_or(std::string{}))));}
  const double slope=octree&&!sheaths?.4:.2;
  const double refine=get(m,"refine",1);const bool given_surface=m.contains("surface_size"),given_bulk=m.contains("bulk_size"),given_distance=m.contains("distance_max");
  double bulk=given_bulk?get(m,"bulk_size",0):std::min(debye/2,span/4)/refine;
  const auto sheath=[&](int tag){return std::min({emitted(tag)/per_debye,debye/per_debye,span/per_pit})/refine;};
  // The Gmsh generator starts from these sizes, solves test fields and meshes again until their error is below this number. Written sizes stay.
  bool written_size=given_surface||given_bulk||given_distance;for(auto &node:*m["parts"].as_array())written_size=written_size||node.as_table()->contains("surface_size");
  const double field_error=get(m,"field_error",written_size?0:.02)/(refine*refine);
  double surface=none,area=0,facets=0;std::string reason;
  auto &parts=*m["parts"].as_array();toml::array rows;
  // Free-standing solids, for the gaps between them: centre, half extents of the bounding box, radius of a sphere (otherwise 0).
  struct Solid {std::string name,body;V3 center,half;double radius;};std::vector<Solid> solids;bool flat=false;
  for(auto &node:parts) {
    const auto &p=*node.as_table();const auto kind=p["kind"].value_or(std::string{});flat=flat||(kind=="ground"&&!p.contains("profile_x"));
    const auto center=vec(p["center"],{});const auto size=vec(p["size"],{}),radii=vec(p["radii"],{}),angle=vec(p["rotation"],{0,0,0});const double r=get(p,"radius",0),z=get(p,"height",0)/2;
    V3 half{};
    if(kind=="sphere")half={r,r,r};else if(kind=="ellipsoid")half={radii[0],radii[1],radii[2]};else if(kind=="cylinder"||kind=="tube")half={r,r,z};else if(kind=="box")half={size[0]/2,size[1]/2,size[2]/2};else continue;
    for(int axis=0;axis<3&&kind!="sphere";++axis){const int a=(axis+1)%3,b=(axis+2)%3;const double co=std::abs(std::cos(angle[axis]*pi/180)),si=std::abs(std::sin(angle[axis]*pi/180));const double u=half[a],v=half[b];half[a]=co*u+si*v;half[b]=si*u+co*v;}
    solids.push_back({p["name"].value_or(std::string{}),p["body"].value_or(std::string{}),{center[0],center[1],center[2]},half,kind=="sphere"?r:0});
  }
  const auto gap=[&](const std::string &name) { // distance to the nearest other solid or to the flat ground; 0 where they touch
    double least=none;const auto self=std::find_if(solids.begin(),solids.end(),[&](const Solid &s){return s.name==name;});if(self==solids.end())return least;
    if(flat&&self->center[2]>self->half[2])least=self->center[2]-self->half[2];
    for(const auto &o:solids)if(o.name!=name&&(o.body.empty()||o.body!=self->body)) {
      double between=0;for(int a=0;a<3;++a)between=std::max(between,std::abs(o.center[a]-self->center[a])-o.half[a]-self->half[a]);
      if(o.radius>0&&self->radius>0)between=std::max(between,norm(o.center-self->center)-o.radius-self->radius);
      if(between>1e-9*span)least=std::min(least,between);
    }return least;
  };
  // A thin plate or wall takes its size from its width; its edge faces may be up to about four times longer than thick.
  const auto thin=[](double thickness,double width){return std::min(width/4,std::max(4*thickness,width/20));};
  const auto note=[&](double h,int tag,double shape){return h>=(1-1e-12)*bulk?"bulk size":h>=(1-1e-12)*shape?"shape":emitted(tag)<debye?"Debye length of the emitted particles":h>=(1-1e-12)*span/per_pit/refine?"box width":"Debye length";};
  for(auto &node:parts) {
    auto &p=*node.as_table();const auto kind=p["kind"].value_or(std::string{}),name=p["name"].value_or(std::string{});const int tag=c.surfaces.at(name);
    const auto size=vec(p["size"],{}),radii=vec(p["radii"],{});const double r=get(p,"radius",0),depth=get(p,"depth",0),height=std::abs(get(p,"height",0));
    const auto smallest=[](const std::vector<double> &v){return *std::min_element(v.begin(),v.end());};
    double shape=none,s=0; // the size the shape asks for, and the surface area
    if(kind=="ground")s=(hi[0]-lo[0])*(hi[1]-lo[1]);
    else if(kind=="sphere"||(kind=="boulder"&&radii.empty())){shape=r/per_radius;s=4*pi*r*r;}
    else if(kind=="ellipsoid"||kind=="boulder"){shape=smallest(radii)/(octree?4:per_radius);const double a=*std::max_element(radii.begin(),radii.end());s=4*pi*a*a;}
    else if(kind=="cylinder"){shape=std::min(r/(octree?4:6),thin(height,2*r));s=2*pi*r*(r+height);}
    else if(kind=="tube"){const double inner=get(p,"inner_radius",0),wall=r-inner;shape=std::min(inner/4,thin(std::min(wall,height),std::max(wall,height)));if(wall<height)shape=std::min(shape,std::max(4*wall,inner/10));s=2*pi*(r+inner)*(height+r-inner);}
    else if(kind=="box"){auto e=size;std::sort(e.begin(),e.end());shape=thin(e[0],e[1]);s=2*(size[0]*size[1]+size[1]*size[2]+size[2]*size[0]);}
    else if(kind=="plate"){const double hole=get(p,"hole_radius",0);shape=thin(get(p,"thickness",0),hole>0?hole:span);s=2*(hi[0]-lo[0])*(hi[1]-lo[1]);}
    else if(kind=="rectangular_pit"||kind=="trench"){shape=std::min(smallest(size)*std::min(1.,get(p,"waist",1))/per_pit,depth/4);s=2*depth*(size[0]+size[1]);}
    else if(kind=="cylindrical_pit"){shape=std::min(2*r*std::min(1.,get(p,"waist",1))/per_pit,depth/4);s=2*pi*r*depth;}
    else if(kind=="crater"){shape=std::min(r/per_radius,depth/2);if(get(p,"rim_width",0)>0)shape=std::min(shape,get(p,"rim_width",0)/2);s=pi*(r*r+depth*depth);}
    else if(kind=="step"){shape=height/4;s=2*height*(size[0]+size[1]);}
    else if(kind=="obj") { // half the smallest extent plays the part of the radius
      std::ifstream in(std::filesystem::path(c.path).parent_path()/p["path"].value_or(std::string{}));std::string line;std::array<double,3> low{none,none,none},high{-none,-none,-none};
      while(std::getline(in,line))if(line.rfind("v ",0)==0) {std::istringstream xyz(line.substr(2));for(int a=0;a<3;++a){double x=0;if(xyz>>x){low[a]=std::min(low[a],x);high[a]=std::max(high[a],x);}}}
      auto scale=p["scale"].is_array()?vec(p["scale"],{}):std::vector<double>(3,get(p,"scale",1));double least=none,most=0;
      for(int a=0;a<3&&high[0]>=low[0]&&scale.size()==3;++a){const double e=(high[a]-low[a])*scale[a];least=std::min(least,e);most=std::max(most,e);}
      if(most>0){shape=least/2/per_radius;s=pi*most*most;}
    }
    if(get(p,"rim_radius",0)>0)shape=std::min(shape,get(p,"rim_radius",0));
    const bool written=given_surface||p.contains("surface_size");
    double h=written?get(p,"surface_size",get(m,"surface_size",0)):std::min({shape/refine,sheath(tag),bulk});const double free=gap(name)/2/refine;const bool narrow=!written&&free<h;
    if(narrow)h=std::max(free,h/4);
    const double limit=written||narrow?h:std::min({sheath(tag),bulk,2*shape/refine}); // for the meshes after the first one
    if(kind=="ground")surface=h;
    else if(!p.contains("surface_size"))p.insert("surface_size",h);
    if(octree&&!written&&(kind=="box"||kind=="cylinder"))p.insert_or_assign("edge_size",h/2); // the field is singular at the edges
    area+=s;facets+=2*s/(2*tet*slope/refine*h*h);
    toml::table row;row.insert("name",name);row.insert("size",h);row.insert("limit",limit);if(p.contains("edge_size"))row.insert("edge_size",h/2);row.insert("limited_by",written?"case":narrow?"gap":note(h,tag,shape/refine));rows.push_back(row);
  }
  if(!is_finite(surface)){surface=bulk;for(auto &node:parts)surface=std::min(surface,get(*node.as_table(),"surface_size",bulk));}
  // The Kuhn grid needs one edge length that hits every wall and depth.
  if(c.mesh_mode=="kuhn"&&!m.contains("dx")) {
    double target=surface,fine=0,floor=0;for(auto &node:parts)target=std::min(target,get(*node.as_table(),"surface_size",target));
    std::vector<double> lengths{hi[1]-lo[1]};
    for(auto &node:parts){const auto &p=*node.as_table();if(p["kind"]=="ground")continue;const auto x=vec(p["center"],{}),size=vec(p["size"],{});
      for(int a=0;a<2;++a)for(double side:{-.5,.5})lengths.push_back(x[a]+side*size[a]-lo[a]);
      const double z=p["kind"]=="step"?get(p,"height",0):-get(p,"depth",0);lengths.push_back(std::abs(z));fine=std::max(fine,z);floor=std::min(floor,z);}
    double dx=0;const double width=hi[0]-lo[0];
    for(double n=std::max(1.,std::ceil(width/target*(1-1e-9)));n<=4*std::ceil(width/target)&&dx==0;++n) {
      const double trial=width/n;bool fits=true;for(double x:lengths)fits=fits&&std::abs(x/trial-std::round(x/trial))<=1e-9*std::max(1.,x/trial);
      if(fits)dx=trial;
    }
    const double layers=(fine-floor)/std::max(dx,1e-300)+2*std::log(1+.15*bulk/std::max(dx,1e-300))/std::log(1.15)+(hi[2]-lo[2])/bulk,cells=dx>0?6*width*(hi[1]-lo[1])/(dx*dx)*layers:none;
    const bool forced=c.generator_reason=="explicit mesh.mode";const double limit=std::min(1e6,get(m,"max_tets",5000000));
    if(dx==0||cells>limit) {
      require(!forced,dx==0?"mesh.sizing auto: no Kuhn edge length fits all walls and depths; set mesh.dx, or use mesh.mode auto or gmsh":"mesh.sizing auto: the Kuhn grid needs about "+std::to_string(static_cast<long long>(cells))+" tetrahedra; set mesh.dx, or use mesh.mode auto or gmsh");
      c.mesh_mode="gmsh";c.generator_reason=dx==0?"no Kuhn edge length fits all walls and depths":"the uniform horizontal Kuhn grid would need about "+std::to_string(static_cast<long long>(cells))+" tetrahedra";
    } else {
      m.insert("dx",dx);surface=dx;if(!m.contains("z_grading"))m.insert("z_grading",true);
      bulk=std::max(bulk,dx);facets=0;area=0;c.data->sizing.insert("kuhn_dx",dx);c.data->sizing.insert("estimated_tetrahedra",static_cast<std::int64_t>(cells));
    }
  }
  bulk=std::max(bulk,surface);for(auto &node:parts)bulk=std::max(bulk,get(*node.as_table(),"surface_size",0));
  if(!given_surface)m.insert("surface_size",surface);
  if(!given_bulk)m.insert("bulk_size",bulk);
  if(!given_distance)m.insert("distance_max",get(m,"distance_min",0)+std::max((bulk-surface)*refine/slope,1e-6*span));
  auto &report=c.data->sizing;report.insert("debye_length",is_finite(debye)?debye:0.);report.insert("surface_size",surface);report.insert("bulk_size",bulk);
  report.insert("distance_max",get(m,"distance_max",0));report.insert("refine",refine);if(field_error>0&&c.mesh_mode=="gmsh")report.insert("field_error",field_error);report.insert("parts",rows);
  if(!report.contains("estimated_tetrahedra")) {
    const double volume=(hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2]),estimate=facets+volume/(tet*bulk*bulk*bulk);report.insert("estimated_tetrahedra",static_cast<std::int64_t>(std::min(estimate,9e15)));
    const double limit=get(m,"max_tets",5000000);std::ostringstream text;text<<std::setprecision(4)<<"mesh.sizing auto: about "<<estimate<<" tetrahedra (surface size "<<surface<<", bulk size "<<bulk<<" for a Debye length of "<<debye<<") exceed mesh.max_tets = "<<limit<<". Use a smaller box, raise mesh.max_tets, or write surface_size and bulk_size";
    require(estimate<=2*limit,text.str());
  }
}
RawMesh case_kuhn(const toml::table &scene,bool validate_only) {
  const auto &d=*scene["domain"].as_table(),&m=*scene["mesh"].as_table();
  auto lo=vec(d["box_min"],{0,0,-1}),hi=vec(d["box_max"],{1,1,2});
  const auto span=std::min(hi[0]-lo[0],hi[1]-lo[1]);
  const double dx=get(m,"dx",get(m,"surface_size",.08*span)),bulk=get(m,"bulk_size",.25*span);
  const std::size_t max=static_cast<std::size_t>(get(m,"max_tets",5000000));
  const bool grading=m["z_grading"].value_or(false),insert=m["insert_feature_nodes"].value_or(false);
  const double lower=(hi[0]-lo[0])/dx*(hi[1]-lo[1])/dx*(hi[2]-lo[2])/(grading?bulk:dx);
  require(is_finite(lower)&&6*lower<=max,"Kuhn grid exceeds mesh.max_tets");
  std::array<std::vector<double>,3> coords;
  coords[0]=uniform(lo[0],hi[0],dx,max);coords[1]=uniform(lo[1],hi[1],dx,max);
  struct Feature {double a,b,c,d,height;};std::vector<Feature> features;
  int material=2,wall=20,conductor=100;double floor=0,fine=get(m,"fine_height",0);
  for(const auto &node:*m["parts"].as_array()) {
    const auto &p=*node.as_table();auto kind=p["kind"].value_or(std::string{});
    const auto model=p["surface_model"].value_or(std::string("insulator"));
    if(kind=="ground") {material=model=="insulator"?p["volume_tag"].value_or(2):0;wall=model=="conductor"?conductor++:20;continue;}
    require(kind=="rectangular_pit"||kind=="trench"||kind=="step","Kuhn requires rectangular features");
    require(!p.contains("rotation")&&!p.contains("rim_radius"),"Kuhn features cannot rotate or round their rim");
    auto center=vec(p["center"],{}),size=vec(p["size"],{});
    Feature f{center[0]-size[0]/2,center[1]-size[1]/2,center[0]+size[0]/2,center[1]+size[1]/2,kind=="step"?get(p,"height",0):-get(p,"depth",0)};
    require(f.a>lo[0]&&f.c<hi[0]&&f.b>lo[1]&&f.d<hi[1],"Kuhn feature must lie strictly inside lateral domain");
    require(f.height>lo[2]&&f.height<hi[2],"Kuhn feature must leave solid below and plasma above");
    for(const auto &old:features)require(f.c<old.a||f.a>old.c||f.d<old.b||f.b>old.d,"Kuhn features overlap/touch");
    for(int a=0;a<2;++a)for(double x:{a==0?f.a:f.b,a==0?f.c:f.d}) {
      if(insert)coords[a].push_back(x);else require(on_node(coords[a],x),"Kuhn feature walls must lie on mesh.dx nodes (or enable insert_feature_nodes)");
    }
    features.push_back(f);floor=std::min(floor,f.height);fine=std::max(fine,f.height);
  }
  for(int a=0;a<2;++a)if(insert){auto &v=coords[a];std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());}
  if(grading) {
    auto low=graded(floor,lo[2],dx,bulk,get(m,"solid_growth",1.2),max);
    std::reverse(low.begin(),low.end());low.pop_back();
    auto mid=fine>floor?uniform(floor,fine,dx,max):std::vector<double>{floor};mid.pop_back();
    auto high=graded(fine,hi[2],dx,bulk,get(m,"growth",1.1),max);
    coords[2]=low;coords[2].insert(coords[2].end(),mid.begin(),mid.end());coords[2].insert(coords[2].end(),high.begin(),high.end());
  }else coords[2]=uniform(lo[2],hi[2],dx,max);
  require(on_node(coords[2],0),"Kuhn ground must lie on a z node");for(auto &f:features)require(on_node(coords[2],f.height),"Kuhn feature heights must lie on z nodes");
  const std::array<std::size_t,3> n{coords[0].size()-1,coords[1].size()-1,coords[2].size()-1};
  require(6.*n[0]*n[1]*n[2]<=max,"Kuhn grid exceeds mesh.max_tets");
  if(validate_only)return {};
  auto nid=[&](std::size_t i,std::size_t j,std::size_t k)->PetscInt{return i+(n[0]+1)*(j+(n[1]+1)*k);};
  auto cell=[&](std::size_t i,std::size_t j,std::size_t k){return (i*n[1]+j)*n[2]+k;};
  std::vector<int> mats(n[0]*n[1]*n[2]);RawMesh raw;
  for(std::size_t k=0;k<=n[2];++k)for(std::size_t j=0;j<=n[1];++j)for(std::size_t i=0;i<=n[0];++i)raw.points.push_back({coords[0][i],coords[1][j],coords[2][k]});
  for(std::size_t i=0;i<n[0];++i)for(std::size_t j=0;j<n[1];++j)for(std::size_t k=0;k<n[2];++k) {
    double x=(coords[0][i]+coords[0][i+1])/2,y=(coords[1][j]+coords[1][j+1])/2,z=(coords[2][k]+coords[2][k+1])/2,h=0;
    for(const auto &f:features)if(x>f.a&&x<f.c&&y>f.b&&y<f.d)h=f.height;
    mats[cell(i,j,k)]=z<h?material:1;
  }
  std::array<int,3> perm{0,1,2};
  do {
    int inversions=0;for(int a=0;a<3;++a)for(int b=a+1;b<3;++b)inversions+=perm[a]>perm[b];
    for(std::size_t i=0;i<n[0];++i)for(std::size_t j=0;j<n[1];++j)for(std::size_t k=0;k<n[2];++k) {
      int mat=mats[cell(i,j,k)];if(!mat)continue;std::array<std::size_t,3> q{i,j,k};RawCell c;c.material=mat;c.v[0]=nid(q[0],q[1],q[2]);
      for(int a=0;a<3;++a){++q[perm[a]];c.v[a+1]=nid(q[0],q[1],q[2]);}
      if(inversions%2)std::swap(c.v[2],c.v[3]);raw.cells.push_back(c);
    }
  }while(std::next_permutation(perm.begin(),perm.end()));
  std::array<bool,3> periodic{};if(auto axes=d["periodic_axes"].as_array())for(auto &v:*axes)periodic[std::string("xyz").find(v.value_or(std::string{}))]=true;
  for(int axis=0;axis<3;++axis) {
    std::array<int,2> other{};int j=0;for(int a=0;a<3;++a)if(a!=axis)other[j++]=a;
    for(std::size_t plane=0;plane<=n[axis];++plane)for(std::size_t u=0;u<n[other[0]];++u)for(std::size_t v=0;v<n[other[1]];++v) {
      std::array<std::size_t,3> q{};q[other[0]]=u;q[other[1]]=v;q[axis]=plane?plane-1:0;
      int a=mats[cell(q[0],q[1],q[2])];q[axis]=plane==n[axis]?plane-1:plane;int b=mats[cell(q[0],q[1],q[2])],tag=0;
      if(plane==0||plane==n[axis]) {if(!periodic[axis]&&a)tag=exterior_tag(d,m,axis,plane!=0);}
      else if(a!=b)tag=a&&b?30:wall;
      if(!tag)continue;q[axis]=plane;std::array<PetscInt,4> corners{};
      for(int z=0;z<4;++z){auto r=q;r[other[0]]+=(z==1||z==2);r[other[1]]+=(z>=2);corners[z]=nid(r[0],r[1],r[2]);}
      for(auto indices:{std::array<int,3>{0,1,2},std::array<int,3>{0,2,3}}){std::array<PetscInt,3> face{corners[indices[0]],corners[indices[1]],corners[indices[2]]};std::sort(face.begin(),face.end());raw.faces[face]=tag;}
    }
  }
  if(material==0) {
    std::vector<PetscInt> remap(raw.points.size(),-1);for(const auto &c:raw.cells)for(auto v:c.v)remap[v]=0;
    std::vector<V3> used;for(std::size_t i=0;i<remap.size();++i)if(remap[i]==0){remap[i]=used.size();used.push_back(raw.points[i]);}
    for(auto &c:raw.cells)for(auto &v:c.v)v=remap[v];std::map<std::array<PetscInt,3>,int> faces;
    for(auto &[f,t]:raw.faces){auto key=f;for(auto &v:key)v=remap[v];require(key[0]>=0,"Invalid Kuhn boundary");faces[key]=t;}raw.faces=std::move(faces);raw.points=std::move(used);
  }
  return raw;
}
std::string mesh_digest(const RawMesh &mesh) {
  std::ostringstream out;out<<std::setprecision(17);
  for(auto &p:mesh.points)out<<p[0]<<','<<p[1]<<','<<p[2]<<'\n';
  for(auto &c:mesh.cells)out<<c.v[0]<<','<<c.v[1]<<','<<c.v[2]<<','<<c.v[3]<<','<<c.material<<'\n';
  for(auto &[f,t]:mesh.faces)out<<f[0]<<','<<f[1]<<','<<f[2]<<','<<t<<'\n';
  return sha256(out.str());
}
std::string distributed_mesh_digest(const Mesh &mesh) {
  // Hash the actual distributed geometry without gathering cells on rank zero.
  // This hierarchical digest includes rank order and therefore the partition.
  SHA256_CTX context;SHA256_Init(&context);
  for(const auto &cell:mesh.cells) {
    std::ostringstream out;out<<std::setprecision(17)<<cell.id<<','<<cell.material;
    for(int i=0;i<4;++i) {
      out<<','<<cell.vertex[i]<<','<<cell.boundary[i];
      for(double x:cell.x[i])out<<','<<x;
    }
    out<<'\n';const auto row=out.str();SHA256_Update(&context,row.data(),row.size());
  }
  unsigned char local[SHA256_DIGEST_LENGTH];SHA256_Final(local,&context);
  std::string hashes(mesh.size*SHA256_DIGEST_LENGTH,'\0');
  MPI_Gather(local,SHA256_DIGEST_LENGTH,MPI_BYTE,hashes.data(),SHA256_DIGEST_LENGTH,MPI_BYTE,0,mesh.comm);
  return mesh.rank==0?sha256("distributed-cells-v1\n"+hashes):std::string{};
}
} // namespace ps
