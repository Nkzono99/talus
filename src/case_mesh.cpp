#include "case_internal.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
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
    if(!model.empty())c.surfaces[name]=model=="open"?50:model=="wall"?20:std::string(side)=="bottom"?10:11;
  }
  require(c.surfaces.size()==3,"Boundary surface names must be unique");
  bool terrain=false,bodies=false,slab=false,ground=false,gmsh=false,features=false,explicit_builtin=false;
  auto parts=m["parts"].as_array();require(!m.contains("parts")||parts,"mesh.parts must be an array of tables");
  std::set<std::string> names;
  int conductor=100;
  if(parts)for(std::size_t i=0;i<parts->size();++i) {
    auto p=(*parts)[i].as_table();require(p,"mesh.parts must contain tables");
    auto name=(*p)["name"].value_or("part"+std::to_string(i));require(!name.empty()&&name.find('.')==std::string::npos&&names.insert(name).second&&!c.surfaces.count(name),"Part names must be unique and contain no dots");
    p->insert_or_assign("name",name);
    auto kind=(*p)["kind"].value_or(std::string{});
    const std::set<std::string> kinds{"slab","ground","rectangular_pit","trench","step","crater","cylindrical_pit","boulder","obj","sphere","ellipsoid","cylinder","box"};
    require(kinds.count(kind),"Unknown mesh part kind: "+kind);
    const bool feature=kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="crater"||kind=="cylindrical_pit"||kind=="boulder";
    features=features||feature||kind=="obj";
    ground=ground||kind=="ground";terrain=terrain||kind=="ground"||feature;slab=slab||kind=="slab";
    bodies=bodies||kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="box";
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
    c.surfaces[name]=model=="conductor"?conductor++:model=="wall"?20:30;
    for(auto key:{"radius","depth","surface_size","rim_width","rim_height","rim_radius","contact_depth"})if(p->contains(key))require(get(*p,key,0)>=0,"Part dimensions must be nonnegative");
    if(p->contains("radius"))require(get(*p,"radius",0)>0,"radius must be positive");
    auto need=[&](const std::string &key){require(p->contains(key),kind+": missing "+key);};
    if(kind=="sphere"||kind=="cylinder"||kind=="crater"||kind=="cylindrical_pit")need("radius");
    if(kind=="cylinder"||kind=="step")need("height");
    if(kind=="rectangular_pit"||kind=="trench"||kind=="crater"||kind=="cylindrical_pit")need("depth");
    if(kind=="rectangular_pit"||kind=="trench"||kind=="step"||kind=="box")need("size");
    if(kind=="ellipsoid")need("radii");if(kind=="obj")need("path");
    if(kind=="boulder")require(p->contains("radius")!=p->contains("radii"),"boulder: choose radius or radii");
    for(auto key:{"size","radii"})if(p->contains(key)){auto v=vec((*p)[key],{});require(v.size()==(feature&&kind!="boulder"?2:3),kind+": invalid dimension count");for(double x:v)require(x>0,"size/radii must be positive");}
    if(kind!="slab"&&kind!="ground") {auto center=vec((*p)["center"],{});require(center.size()==(feature?2:kind=="obj"?center.size():3)&&center.size()>=2&&center.size()<=3,"part.center requires 2 terrain or 3 body coordinates");}
  }
  // Dielectrics with their own permittivity get volume tags 3, 4, ... in the
  // order the distinct values appear; the others stay at tag 2 (fields.epsilon_r).
  std::vector<double> epsilon;
  if(parts)for(auto &node:*parts) {
    auto &p=*node.as_table();if(!p.contains("epsilon_r"))continue;
    const auto name=p["name"].value_or(std::string{}),kind=p["kind"].value_or(std::string{});
    const double value=get(p,"epsilon_r",0);
    require(is_finite(value)&&value>0,name+": epsilon_r must be positive");
    require(p["surface_model"].value_or(std::string("insulator"))=="insulator",name+": epsilon_r requires surface_model insulator");
    require(kind=="ground"||kind=="boulder"||kind=="obj"||kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="box",
            name+": "+kind+" shapes the ground; set epsilon_r on the ground part"+(kind=="slab"?" or fields.epsilon_r":""));
    auto found=std::find(epsilon.begin(),epsilon.end(),value);
    if(found==epsilon.end())found=epsilon.insert(epsilon.end(),value);
    p.insert_or_assign("volume_tag",3+static_cast<int>(found-epsilon.begin()));
  }
  if(!epsilon.empty()) {
    std::ostringstream list;list<<std::setprecision(17);
    for(double value:epsilon)list<<(list.tellp()>0?",":"")<<value;
    c.options["-material_epsilon"]=list.str();c.data->applied_keys["-material_epsilon"]="mesh.parts.<i>.epsilon_r";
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
  auto mode=m["mode"].value_or(std::string("auto"));
  require(mode=="auto"||mode=="slab"||mode=="kuhn"||mode=="gmsh","mesh.mode must be auto/slab/kuhn/gmsh");
  const bool automatic=mode=="auto";
  if(mode=="auto")mode=gmsh||(bodies&&features)?"gmsh":bodies?"builtin":terrain?"kuhn":"slab";
  require(!explicit_builtin||mode!="gmsh","Explicit builtin part conflicts with gmsh scene; use generator=auto for fallback");
  c.generator_reason=!automatic?"explicit mesh.mode":gmsh?"part requests gmsh or has unsupported curved/imported geometry":bodies&&features?"terrain features with bodies require gmsh":bodies?"simple bodies with optional flat ground supported by builtin":terrain?"rectangular terrain supported by Kuhn":"slab/default scene";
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
    const auto tag=model=="conductor"?conductor++:20;
    if(kind=="ground") {material=model=="insulator"?p["volume_tag"].value_or(2):0;wall=tag;continue;}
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
  const bool open=d["boundary"]=="open";
  const auto boundary_tag=[&](int axis,std::size_t plane) {
    const auto model=m["boundary_models"][axis<2?"sides":plane==0?"bottom":"top"].value_or(std::string{});
    return model=="open"?50:model=="wall"?20:open?50:axis<2?20:plane==0?10:11;
  };
  for(int axis=0;axis<3;++axis) {
    std::array<int,2> other{};int j=0;for(int a=0;a<3;++a)if(a!=axis)other[j++]=a;
    for(std::size_t plane=0;plane<=n[axis];++plane)for(std::size_t u=0;u<n[other[0]];++u)for(std::size_t v=0;v<n[other[1]];++v) {
      std::array<std::size_t,3> q{};q[other[0]]=u;q[other[1]]=v;q[axis]=plane?plane-1:0;
      int a=mats[cell(q[0],q[1],q[2])];q[axis]=plane==n[axis]?plane-1:plane;int b=mats[cell(q[0],q[1],q[2])],tag=0;
      if(plane==0||plane==n[axis]) {if(!periodic[axis]&&a)tag=boundary_tag(axis,plane);}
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
