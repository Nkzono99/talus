#include "case_internal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <unordered_map>

namespace ps {
namespace {
using Edge=std::array<PetscInt,2>;
using Tri=std::array<PetscInt,3>;
using Tet=std::array<PetscInt,4>;
constexpr double pi=3.14159265358979323846;
// Initial snapping thresholds from Labelle & Shewchuk (2007), Table 1.
// The graded BCC/Kuhn/transition variants are checked explicitly; the paper's
// uniform BCC angle proof does not apply to this implementation.
constexpr double alpha_long=.21509, alpha_short=.35900;
constexpr double angle_floor=5., angle_ceiling=175.;
double number(const toml::table &t,const char *k,double d) {return t[k].value_or(d);}
V3 vector(const toml::table &t,const char *k,V3 d) {
  if(!t.contains(k))return d;
  auto a=t[k].as_array();require(a&&a->size()==3,std::string(k)+" requires three coordinates");
  for(int i=0;i<3;++i){auto x=(*a)[i].value<double>();require(x&&is_finite(*x),"Expected finite coordinate");d[i]=*x;}return d;
}
struct Body {
  std::string name,kind;
  V3 center{},r{},lower{},upper{};
  std::array<V3,3> rotation{};
  double size=0,edge=0; // edge: size on the edges of a box and the rims of a cylinder, 0 for the surface size
  int material=2,tag=30;
  bool extend_ground=false;
  bool aligned_box=false;
  int cylinder_axis=-1;
  double value(V3 p)const {
    // For a planar body/ground contact, continue the footprint through the
    // ground. Both sides of z=0 then receive identical cuts; ground cells keep
    // their own material. The exposed ground remains exactly planar.
    if(extend_ground&&p[2]<=0)p[2]=1e-9*std::min({r[0],r[1],r[2]});
    p=p-center;V3 q{};
    for(int a=0;a<3;++a)q[a]=dot(rotation[a],p)/r[a];
    if(kind=="box")return std::max({std::abs(q[0]),std::abs(q[1]),std::abs(q[2])})-1;
    // Cut the side on both sides of the constrained cap planes. Classification
    // below clips the material to the cap slab, preserving identical rim faces.
    if(kind=="cylinder")return (cylinder_axis>=0?std::hypot(q[0],q[1]):std::max(std::hypot(q[0],q[1]),std::abs(q[2])))-1;
    return norm(q)-1;
  }
  double distance(V3 p)const;
  double edge_distance(V3 p)const;
  double cut_distance(V3 p)const;
};
Body body(const toml::table &p,double size,int tag) {
  Body b;b.kind=p["kind"].value_or(std::string{});b.name=p["name"].value_or(std::string{});
  b.center=vector(p,"center",{});b.size=number(p,"surface_size",size);b.edge=number(p,"edge_size",0);
  const auto model=p["surface_model"].value_or(std::string("insulator"));
  b.material=model=="insulator"?p["volume_tag"].value_or(2):0;b.tag=model=="insulator"?30:model=="wall"?20:tag;
  if(b.kind=="box")b.r=.5*vector(p,"size",{});
  else if(b.kind=="ellipsoid")b.r=vector(p,"radii",{});
  else {const double radius=number(p,"radius",0);b.r={radius,radius,b.kind=="cylinder"?.5*number(p,"height",0):radius};}
  V3 scale{1,1,1};
  if(auto a=p["scale"].as_array()) {require(a->size()==1||a->size()==3,"scale requires one or three values");for(int i=0;i<3;++i)scale[i]=(*a)[a->size()==1?0:i].value_or(0.);}
  auto angles=vector(p,"rotation",{});
  for(int a=0;a<3;++a) {
    require(b.r[a]>0&&scale[a]>0,"builtin dimensions and scale must be positive");b.r[a]*=scale[a];
    V3 axis{};axis[a]=1;
    for(int j=0;j<3;++j){const double c=std::cos(angles[j]*pi/180),s=std::sin(angles[j]*pi/180);const int u=(j+1)%3,v=(j+2)%3;const double x=axis[u];axis[u]=c*x-s*axis[v];axis[v]=s*x+c*axis[v];}
    b.rotation[a]=axis;
  }
  b.aligned_box=b.kind=="box";
  for(auto axis:b.rotation)for(double x:axis)b.aligned_box=b.aligned_box&&(std::abs(x)<1e-12||std::abs(std::abs(x)-1)<1e-12);
  if(b.kind=="cylinder")for(int a=0;a<3;++a)if(std::abs(std::abs(b.rotation[2][a])-1)<1e-12&&std::abs(b.rotation[2][(a+1)%3])<1e-12&&std::abs(b.rotation[2][(a+2)%3])<1e-12)b.cylinder_axis=a;
  if(b.aligned_box||b.cylinder_axis>=0)for(auto &axis:b.rotation)for(auto &x:axis) {
    if(std::abs(x)<1e-12)x=0;else if(std::abs(std::abs(x)-1)<1e-12)x=std::copysign(1.,x);
  }
  for(int a=0;a<3;++a) {
    V3 v{b.r[0]*b.rotation[0][a],b.r[1]*b.rotation[1][a],b.r[2]*b.rotation[2][a]};
    const double extent=b.kind=="box"?std::abs(v[0])+std::abs(v[1])+std::abs(v[2]):b.kind=="cylinder"?std::hypot(v[0],v[1])+std::abs(v[2]):norm(v);
    b.lower[a]=b.center[a]-extent;b.upper[a]=b.center[a]+extent;
  }
  return b;
}
// Euclidean distance to an ellipse/ellipsoid, including the singular interior
// solution on the shortest semi-axis. The monotone secular equation is solved
// in physical coordinates, independently of the implicit sign function.
double ellipsoid_distance(V3 p,V3 r,int dimensions=3) {
  double rmin=r[0],scaled=0;
  for(int a=0;a<dimensions;++a){p[a]=std::abs(p[a]);rmin=std::min(rmin,r[a]);scaled+=p[a]*p[a]/(r[a]*r[a]);}
  if(std::abs(scaled-1)<1e-14)return 0;
  double low=scaled<1?-rmin*rmin:0,high=scaled<1?0:norm(p)*norm(r);
  auto f=[&](double l){double sum=0;for(int a=0;a<dimensions;++a){double q=r[a]*p[a]/(r[a]*r[a]+l);sum+=q*q;}return sum;};
  double singular=0;bool can_singular=scaled<1;
  for(int a=0;a<dimensions;++a)if(r[a]==rmin){if(p[a]>0)can_singular=false;}else{double q=r[a]*p[a]/(r[a]*r[a]-rmin*rmin);singular+=q*q;}
  if(can_singular&&singular<=1) {
    double d2=rmin*rmin*(1-singular);
    for(int a=0;a<dimensions;++a)if(r[a]!=rmin){double q=r[a]*r[a]*p[a]/(r[a]*r[a]-rmin*rmin);d2+=(q-p[a])*(q-p[a]);}
    return std::sqrt(d2);
  }
  for(int i=0;i<48;++i){double mid=.5*(low+high);if(f(mid)>1)low=mid;else high=mid;}
  double d2=0,l=.5*(low+high);
  for(int a=0;a<dimensions;++a){double q=r[a]*r[a]*p[a]/(r[a]*r[a]+l);d2+=(q-p[a])*(q-p[a]);}return std::sqrt(d2);
}
double Body::distance(V3 p)const {
  p=p-center;V3 q{};for(int a=0;a<3;++a)q[a]=dot(rotation[a],p);
  if(kind=="box") {
    V3 delta{};double maximum=-std::numeric_limits<double>::infinity();
    for(int a=0;a<3;++a){double d=std::abs(q[a])-r[a];maximum=std::max(maximum,d);delta[a]=std::max(0.,d);}
    return std::abs(norm(delta)+std::min(0.,maximum));
  }
  if(kind=="cylinder") {
    double radial=ellipsoid_distance({q[0],q[1],0},r,2);
    if(q[0]*q[0]/(r[0]*r[0])+q[1]*q[1]/(r[1]*r[1])<1)radial=-radial;
    double axial=std::abs(q[2])-r[2];
    return std::abs(std::hypot(std::max(0.,radial),std::max(0.,axial))+std::min(0.,std::max(radial,axial)));
  }
  if(r[0]==r[1]&&r[1]==r[2])return std::abs(norm(q)-r[0]);
  return ellipsoid_distance(q,r);
}
// Distance to the edges of a box or to the rims of a cylinder, where the field of a body concentrates; infinite for a smooth body.
double Body::edge_distance(V3 p)const {
  p=p-center;V3 q{};for(int a=0;a<3;++a)q[a]=std::abs(dot(rotation[a],p))-r[a];
  if(kind=="cylinder")return std::hypot(std::hypot(q[0]+r[0],q[1]+r[1])-r[0],q[2]);
  if(kind!="box")return std::numeric_limits<double>::infinity();
  double least=std::numeric_limits<double>::infinity();
  for(int a=0;a<3;++a)least=std::min(least,norm({std::max(0.,q[a]),q[(a+1)%3],q[(a+2)%3]}));
  return least;
}
// Distance to the surface that cuts the tetrahedra. The side of a cylinder cuts them along the whole axis; its caps are grid planes.
// The sides of a body on the ground go on below it.
double Body::cut_distance(V3 p)const {
  if(extend_ground)p[2]=std::max(p[2],center[2]);
  if(cylinder_axis<0)return distance(p);
  p=p-center;return std::abs(std::hypot(dot(rotation[0],p),dot(rotation[1],p))-r[0]);
}
// Integer topology, physical coordinates: each root brick can be bisected in
// all three directions. All hanging edges are explicitly subdivided before a
// shared face is coned to cell centres. No independent face triangulations.
using Key=std::array<int,3>;
struct KeyHash {std::size_t operator()(const Key &k)const {std::size_t h=0;for(int x:k)h=h*1000003u+std::hash<int>{}(x);return h;}};
struct Brick {Key key;int width;};
struct Grid {
  static constexpr int unit=1<<18;
  struct Knot {int key;double x;};
  std::array<std::vector<Knot>,3> knots; // both ends of the box and the planes of the bodies; the coordinate is linear in the key between them
  std::array<std::set<int>,3> planes;
  std::array<bool,3> periodic{};
  std::unordered_map<Key,int,KeyHash> leaves;
  Key extent{};
  V3 point(Key k)const {
    V3 p{};
    for(int a=0;a<3;++a) {
      const auto &line=knots[a];std::size_t i=1;while(i+1<line.size()&&k[a]>=line[i].key)++i;
      const auto &low=line[i-1],&high=line[i];p[a]=k[a]==high.key?high.x:low.x+double(k[a]-low.key)/(high.key-low.key)*(high.x-low.x);
    }return p;
  }
  Brick locate(Key p)const {
    for(int a=0;a<3;++a)if(p[a]<0||p[a]>=extent[a]){if(!periodic[a])return {{},0};p[a]=(p[a]%extent[a]+extent[a])%extent[a];}
    for(int w=unit;w;w/=2){Key k{};for(int a=0;a<3;++a)k[a]=p[a]/w*w;auto it=leaves.find(k);if(it!=leaves.end()&&it->second==w)return {k,w};}
    throw std::runtime_error("builtin missing background brick");
  }
  void split(Brick b) {
    require(b.width>=4,"builtin refinement depth exceeded");leaves.erase(b.key);
    for(int i=0;i<8;++i){auto k=b.key;for(int a=0;a<3;++a)k[a]+=(i>>a&1)*(b.width/2);leaves.emplace(k,b.width/2);}
  }
  std::vector<Brick> ordered()const {
    std::vector<Brick> v;v.reserve(leaves.size());for(auto [k,w]:leaves)v.push_back({k,w});std::sort(v.begin(),v.end(),[](auto a,auto b){return a.key<b.key;});return v;
  }
  void balance(double max_tets) {
    for(;;) {
      std::map<Key,int> refine;
      for(auto [key,width]:leaves) {
        for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j)for(int k=-1;k<=1;++k) {
          if(i==0&&j==0&&k==0)continue;Key p{};int offset[3]={i,j,k};
          for(int a=0;a<3;++a)p[a]=key[a]+(offset[a]<0?-1:offset[a]>0?width:width/2);
          auto neighbor=locate(p);if(neighbor.width>2*width)refine[neighbor.key]=neighbor.width;
        }
        // Paired periodic faces use identical quad subdivisions, including
        // reflected corner/edge closure. Balance alone only ensures a 2:1 ratio.
        for(int a=0;a<3;++a)if(periodic[a]&&(key[a]==0||key[a]+width==extent[a])) {
          Key p=key;for(int b=0;b<3;++b)p[b]+=width/2;p[a]=key[a]==0?extent[a]-1:0;
          auto n=locate(p);if(n.width>width)refine[n.key]=n.width;
        }
      }
      if(refine.empty())break;
      for(auto [k,w]:refine)split({k,w});
      require(12.*leaves.size()<=max_tets,"builtin background exceeds mesh.max_tets");
    }
  }
};
// A plane of a body, or the ground without one, across an axis of the grid. area is the part of the plane that bricks have to follow.
struct Plane {double x,size,area;const Body *body;int key=0;};
// Choose the grid line of every plane of an axis, and add them to line, which holds both ends of the box. A line on an
// odd multiple of a small width needs bricks of that width along the plane, and a line far from its place in a uniform
// grid stretches the bricks beside it. The choice costs the fewest bricks: their number along each plane, plus
// twice the square of the stretch beside it, plus the bricks that the stretch makes too long and splits.
void place(std::vector<Plane> &row,std::vector<Grid::Knot> &line,double scale) {
  struct Choice {int key;double own,total;std::size_t from;};
  struct Group {double x;std::vector<Plane *> planes;std::vector<Choice> choices;};
  std::stable_sort(row.begin(),row.end(),[](const Plane &p,const Plane &q){return p.x<q.x;});
  std::vector<Group> groups{{line.front().x,{},{{0,0,0,0}}}};
  for(auto &p:row){if(groups.size()==1||p.x>groups.back().x)groups.push_back({p.x,{},{}});groups.back().planes.push_back(&p);}
  groups.push_back({line.back().x,{},{{line.back().key,0,0,0}}});
  const auto width=[&](const Plane &p,int key){int w=Grid::unit;while(w>1&&(w/scale>1.45*p.size*(1+1e-12)||key%w))w/=2;return w/scale;};
  const auto bricks=[&](const Plane &p,int key){const double w=width(p,key);return p.area/(w*w);};
  for(std::size_t i=1;i<groups.size();++i) {
    auto &group=groups[i];const auto &before=groups[i-1];
    if(i+1<groups.size()) {
      const double ideal=(group.x-line.front().x)*scale;std::set<int> keys;
      for(int w=Grid::unit;w>=4;w/=2)for(int n=int(ideal/w)-1;n<=int(ideal/w)+2;++n)if(n>0&&double(n)*w<line.back().key)keys.insert(n*w);
      for(int key:keys){double own=0;for(auto p:group.planes)own+=bricks(*p,key);group.choices.push_back({key,own,0,0});}
    }
    for(auto &c:group.choices) {
      double best=std::numeric_limits<double>::infinity();
      for(std::size_t j=0;j<before.choices.size();++j) {
        const auto &b=before.choices[j];if(b.key>=c.key)continue;
        const double longer=(group.x-before.x)*scale/(c.key-b.key),stretch=std::max(longer,1/longer);if(stretch>2)continue;
        double cost=b.total+2*(stretch-1)*(stretch-1)*(b.own+c.own);
        for(auto [side,key]:{std::pair<const Group *,int>(&before,b.key),std::pair<const Group *,int>(&group,c.key)})for(auto p:side->planes)if(width(*p,key)*longer>1.6*p->size)cost+=1.5*bricks(*p,key);
        if(cost<best){best=cost;c.from=j;}
      }
      c.total=best+c.own;
    }
  }
  require(std::isfinite(groups.back().choices.front().total),"builtin cannot separate planes of the bodies that almost coincide; use gmsh");
  for(std::size_t i=groups.size()-1,choice=groups.back().choices.front().from;--i>0;choice=groups[i].choices[choice].from) {
    const int key=groups[i].choices[choice].key;for(auto p:groups[i].planes)p->key=key;line.insert(line.begin()+1,{key,groups[i].x});
  }
}
Grid background(V3 lo,V3 hi,const std::vector<Body>&bodies,double small,double bulk,double dmin,double dmax,double growth,bool ground,const toml::table&domain,double max_tets) {
  Grid g;
  if(auto axes=domain["periodic_axes"].as_array())for(auto &v:*axes)g.periodic[std::string("xyz").find(v.value_or(std::string{}))]=true;
  double root_size=1.45*bulk;
  // Choose a common spacing that fits the domain without rounding a bulk cell
  // upward and consequently subdividing the entire far field once more.
  for(int a=0;a<3;++a){const double length=hi[a]-lo[a];root_size=std::min(root_size,length/std::ceil(length/(1.45*bulk)));}
  const double tolerance=1e-12*std::min(hi[0]-lo[0],hi[1]-lo[1]);
  // Explicit curved contacts retain the previously tested root layout. Auto
  // rejects these zero-width wedges before building the background.
  const bool curved_contact=ground&&std::any_of(bodies.begin(),bodies.end(),[&](const Body &b){return !b.aligned_box&&b.cylinder_axis!=2&&std::abs(b.lower[2])<tolerance;});
  // The root bricks do not know the bodies. Each plane of a body is moved onto a
  // grid line of bricks with about its surface size, and the bricks around the
  // body are split until none has the plane inside.
  std::array<std::vector<Plane>,3> planes;V3 spacing{};
  for(int a=0;a<3;++a) {
    auto &row=planes[a];if(ground&&a==2)row.push_back({0,small,(hi[0]-lo[0])*(hi[1]-lo[1]),nullptr});
    for(const auto &b:bodies)if(b.aligned_box||b.cylinder_axis==a) {
      double area=1;for(int j=0;j<3;++j)if(j!=a)area*=std::min(hi[j]-lo[j],b.upper[j]-b.lower[j]+4*b.size);
      for(double x:{b.lower[a],b.upper[a]})row.push_back({x,b.size,area,&b});
    }
    const double length=hi[a]-lo[a];auto &line=g.knots[a];line={{0,lo[a]}};
    if(curved_contact) {
      std::sort(row.begin(),row.end(),[](const Plane &p,const Plane &q){return p.x<q.x;});
      double last=lo[a];
      for(std::size_t i=0;i<=row.size();++i){const double x=i<row.size()?row[i].x:hi[a];if(x>last){const double n=std::ceil((x-last)/(1.45*bulk));require(n+line.back().key/Grid::unit<8192,"builtin background axis exceeds integer topology limit");line.push_back({line.back().key+int(n)*Grid::unit,x});last=x;}if(i<row.size())row[i].key=line.back().key;}
      spacing[a]=0;
    }else {
      const double roots=std::max(1.,std::round(length/root_size));require(roots<8192,"builtin background axis exceeds integer topology limit");
      const int end=int(roots)*Grid::unit;line.push_back({end,hi[a]});spacing[a]=length/end;place(row,line,end/length);
    }
    for(const auto &k:line)g.planes[a].insert(k.key);
    g.extent[a]=line.back().key;
  }
  auto threshold=[&](double distance,double h){double slope=std::min((bulk-h)/(dmax-dmin),growth-1);return std::min(bulk,h+slope*std::max(0.,distance-dmin));};
  auto size=[&](V3 p,double radius) {
    double h=bulk;if(ground)h=std::min(h,threshold(std::max(0.,std::abs(p[2])-radius),small));
    for(const auto &b:bodies) {
      double distance=b.distance(p),edge=b.edge>0?b.edge_distance(p):std::numeric_limits<double>::infinity();
      // Periodic copies affect refinement only, never duplicate materials.
      for(int a=0;a<3;++a)if(g.periodic[a])for(int sign:{-1,1}){auto q=p;q[a]+=sign*(hi[a]-lo[a]);distance=std::min(distance,b.distance(q));if(b.edge>0)edge=std::min(edge,b.edge_distance(q));}
      h=std::min(h,threshold(std::max(0.,distance-radius),b.size));
      h=std::min(h,b.edge+std::max(0.,edge-radius));
    }return h;
  };
  require(12.*(g.extent[0]/Grid::unit)*(g.extent[1]/Grid::unit)*(g.extent[2]/Grid::unit)<=max_tets,"builtin background exceeds mesh.max_tets");
  std::vector<Brick> pending;
  for(int i=0;i<g.extent[0];i+=Grid::unit)for(int j=0;j<g.extent[1];j+=Grid::unit)for(int k=0;k<g.extent[2];k+=Grid::unit)pending.push_back({{i,j,k},Grid::unit});
  while(!pending.empty()) {
    auto b=pending.back();pending.pop_back();Key end=b.key;for(int a=0;a<3;++a)end[a]+=b.width;
    auto lower=g.point(b.key),upper=g.point(end),delta=upper-lower;double h=size(.5*(lower+upper),.5*norm(delta));
    const auto straddles=[&] {
      for(int a=0;a<3;++a)for(const auto &p:planes[a])if(p.key>b.key[a]&&p.key<end[a]) {
        bool near=true;for(int j=0;p.body&&j<3;++j)if(j!=a)near=near&&upper[j]>=p.body->lower[j]-2*p.size&&lower[j]<=p.body->upper[j]+2*p.size;
        if(near)return true;
      }return false;
    };
    // The bricks that a plane stretches may be a tenth longer than the others.
    if(b.width*std::max({spacing[0],spacing[1],spacing[2]})>1.45*h*(1+1e-12)||std::max({delta[0],delta[1],delta[2]})>(curved_contact?1.45:1.6)*h*(1+1e-12)||straddles()) {
      require(b.width>=4,"builtin refinement depth exceeded");
      for(int i=0;i<8;++i){auto k=b.key;for(int a=0;a<3;++a)k[a]+=(i>>a&1)*(b.width/2);pending.push_back({k,b.width/2});}
    }else g.leaves.emplace(b.key,b.width);
    require(12.*(g.leaves.size()+pending.size())<=max_tets,"builtin background exceeds mesh.max_tets");
  }
  g.balance(max_tets);
return g;
}
double determinant(const Tet&t,const std::vector<V3>&p) {return dot(p[t[1]]-p[t[0]],cross(p[t[2]]-p[t[0]],p[t[3]]-p[t[0]]));}
std::pair<double,double> angles(const Tet&t,const std::vector<V3>&p) {
  std::array<V3,4> n{};
  for(int i=0;i<4;++i) {int a=(i+1)%4,b=(i+2)%4,c=(i+3)%4;n[i]=cross(p[t[b]]-p[t[a]],p[t[c]]-p[t[a]]);if(dot(n[i],p[t[i]]-p[t[a]])>0)n[i]=-1.*n[i];const double length=norm(n[i]);if(length==0)return {0,180};n[i]=(1/length)*n[i];}
  double low=180,high=0;for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){const double angle=std::acos(std::clamp(-dot(n[i],n[j]),-1.,1.))*180/pi;low=std::min(low,angle);high=std::max(high,angle);}return {low,high};
}
Tri face(const Tet&t,int i) {Tri f{};int k=0;for(int j=0;j<4;++j)if(j!=i)f[k++]=t[j];std::sort(f.begin(),f.end());return f;}
Edge edge(PetscInt a,PetscInt b){return {std::min(a,b),std::max(a,b)};}

// Small combinatorial triangulation compiler. Boundary diagonals determine the
// cut stencils; enumerate up to three tetrahedra once per sign/diagonal pattern.
// Local vertices 0..3 are lattice points, 4..9 are edge midpoints. Exact integer
// support masks reject illegal diagonals without floating geometric predicates.
using LocalTet=std::array<int,4>;
using LocalTri=std::array<int,3>;
struct Template {std::vector<LocalTet> cells;};
LocalTri lface(const LocalTet&t,int i){LocalTri f{};int k=0;for(int j=0;j<4;++j)if(j!=i)f[k++]=t[j];std::sort(f.begin(),f.end());return f;}
const std::array<std::array<int,2>,6> edges{{{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}}};
int cut(int a,int b){if(a>b)std::swap(a,b);for(int i=0;i<6;++i)if(edges[i][0]==a&&edges[i][1]==b)return i+4;throw std::runtime_error("Invalid cut edge");}
std::vector<Template> compile(const std::vector<LocalTri>&boundary,const std::array<int,10>&support,const std::array<bool,10>&zero) {
  std::set<LocalTri> shell(boundary.begin(),boundary.end());std::set<int> vertices;for(auto f:shell)vertices.insert(f.begin(),f.end());std::vector<int> v(vertices.begin(),vertices.end());
  std::vector<LocalTet> candidates;std::vector<std::array<LocalTri,4>> faces;
  for(std::size_t a=0;a<v.size();++a)for(std::size_t b=a+1;b<v.size();++b)for(std::size_t c=b+1;c<v.size();++c)for(std::size_t d=c+1;d<v.size();++d) {
    LocalTet t{v[a],v[b],v[c],v[d]};int mask=0;bool allzero=true;for(int x:t){mask|=support[x];allzero=allzero&&zero[x];}if(mask!=15||allzero)continue;
    bool valid=true;std::array<LocalTri,4> fs;
    for(int j=0;j<4;++j){auto f=lface(t,j);fs[j]=f;const int maskf=support[f[0]]|support[f[1]]|support[f[2]];if((maskf!=15||(zero[f[0]]&&zero[f[1]]&&zero[f[2]]))&&!shell.count(f))valid=false;}
    if(valid){candidates.push_back(t);faces.push_back(fs);}
  }
  std::vector<Template> out;
  auto accept=[&](std::initializer_list<int> ids) {
    std::map<LocalTri,int> counts;for(int i:ids)for(auto f:faces[i])++counts[f];
    for(auto f:shell)if(counts[f]!=1)return;
    for(auto [f,count]:counts)if(count!=(shell.count(f)?1:2))return;
    Template result;for(int i:ids)result.cells.push_back(candidates[i]);out.push_back(result);
  };
  for(int a=0;a<int(candidates.size());++a){accept({a});for(int b=a+1;b<int(candidates.size());++b){accept({a,b});for(int c=b+1;c<int(candidates.size());++c)accept({a,b,c});}}
  return out;
}
struct Cutter {
  std::map<std::vector<LocalTri>,std::vector<Template>> cache;
  const std::vector<V3>& original;
  const std::vector<int>& color;
  std::vector<V3>& points;
  std::vector<int>& signs;
  const std::map<Edge,PetscInt>& cuts;
  bool bcc;
  std::vector<LocalTri> polygon(std::vector<int> p,bool diagonal) {
    std::vector<LocalTri> out;
    if(p.size()==3)out.push_back({p[0],p[1],p[2]});
    else if(p.size()==4){if(diagonal)std::rotate(p.begin(),p.begin()+1,p.end());out.push_back({p[0],p[1],p[2]});out.push_back({p[0],p[2],p[3]});}
    for(auto &f:out)std::sort(f.begin(),f.end());return out;
  }
  std::vector<Tet> split(const Tet&t) {
    std::array<int,10> support{};std::array<bool,10> zero{};std::array<PetscInt,10> id{};
    for(int i=0;i<4;++i){support[i]=1<<i;zero[i]=signs[t[i]]==0;id[i]=t[i];}
    for(int j=0;j<6;++j){const auto e=edges[j];support[j+4]=(1<<e[0])|(1<<e[1]);zero[j+4]=true;if(signs[t[e[0]]]*signs[t[e[1]]]<0)id[j+4]=cuts.at(edge(t[e[0]],t[e[1]]));}
    std::vector<int> interface;
    for(int i=0;i<4;++i)if(zero[i])interface.push_back(i);
    for(int j=0;j<6;++j)if(signs[t[edges[j][0]]]*signs[t[edges[j][1]]]<0)interface.push_back(j+4);
    if(interface.size()==4) {
      std::vector<int> pos,neg;for(int i=0;i<4;++i)(signs[t[i]]>0?pos:neg).push_back(i);
      interface={cut(pos[0],neg[0]),cut(pos[0],neg[1]),cut(pos[1],neg[1]),cut(pos[1],neg[0])};
    }
    double best=-1;std::vector<Tet> answer;
    for(int diag=0;diag<(interface.size()==4?2:1);++diag) {
      std::vector<Tet> combined;double score=180;bool valid=true;
      for(int side:{-1,1}) {
        std::vector<LocalTri> boundary=polygon(interface,diag);
        for(int opposite=0;opposite<4;++opposite) {
          std::vector<int> f;for(int i=0;i<4;++i)if(i!=opposite)f.push_back(i);
          std::vector<int> poly;
          for(int j=0;j<3;++j) {const int a=f[j],b=f[(j+1)%3];if(side*signs[t[a]]>=0)poly.push_back(a);if(signs[t[a]]*signs[t[b]]<0)poly.push_back(cut(a,b));}
          bool choice=false;
          if(poly.size()==4) {
            if(bcc) {
            // On a truncated black edge choose the diagonal incident on its cut.
            // Otherwise use the BCC parity rule on the whole black edge.
            int black=-1;for(int j=0;j<3;++j)if(color[t[f[j]]]==color[t[f[(j+1)%3]]])black=j;
            if(black>=0) {
              const int a=f[black],b=f[(black+1)%3];
              if(signs[t[a]]*signs[t[b]]<0) {
                const int c=cut(a,b);choice=(std::find(poly.begin(),poly.end(),c)-poly.begin())%2;
              }else {
                const int at=std::find(poly.begin(),poly.end(),a)-poly.begin();
                const int across=poly[(at+2)%4];auto e=edges[across-4];
                const auto q=.5*(original[t[e[0]]]+original[t[e[1]]]);int parity=0;
                for(int k=0;k<3;++k)parity+=original[t[a]][k]>q[k];
                const bool take=(parity%2)==(color[t[a]]==0?1:0);choice=take?at%2:!(at%2);
              }
            }else {choice=(std::min_element(poly.begin(),poly.end(),[&](int a,int b){return id[a]<id[b];})-poly.begin())%2;}
            }else {
            choice=(std::min_element(poly.begin(),poly.end(),[&](int a,int b){return id[a]<id[b];})-poly.begin())%2;
            }
          }
          auto triangles=polygon(poly,choice);boundary.insert(boundary.end(),triangles.begin(),triangles.end());
        }
        std::sort(boundary.begin(),boundary.end());
        auto it=cache.find(boundary);if(it==cache.end())it=cache.emplace(boundary,compile(boundary,support,zero)).first;
        double sidebest=-1;std::vector<Tet> sidetets;
        for(auto &pattern:it->second) {
          std::vector<Tet> trial;double quality=180;
          for(auto v:pattern.cells) {
            Tet cell{};std::vector<V3> reference(4);
            for(int j=0;j<4;++j){cell[j]=id[v[j]];reference[j]=v[j]<4?original[t[v[j]]]:.5*(original[t[edges[v[j]-4][0]]]+original[t[edges[v[j]-4][1]]]);}
            const double orientation=determinant({0,1,2,3},reference);
            if(orientation<0)std::swap(cell[2],cell[3]);
            if(orientation==0||determinant(cell,points)<=0){quality=-1;break;}
            const auto range=angles(cell,points);quality=std::min({quality,range.first,180-range.second});trial.push_back(cell);
          }
          if(quality>sidebest){sidebest=quality;sidetets=std::move(trial);}
        }
        if(sidebest<0){valid=false;break;}score=std::min(score,sidebest);combined.insert(combined.end(),sidetets.begin(),sidetets.end());
        // The caller classifies from strict signs; all new vertices lie on zero.
      }
      if(valid&&score>best){best=score;answer=std::move(combined);}
    }
    require(best>=0,"builtin could not construct a positive compatible cut stencil; refine surface_size");return answer;
  }
};
} // namespace

bool case_builtin_rounded_features(const toml::table &scene) {
  for(const auto &n:*scene["mesh"]["parts"].as_array()) {
    const auto &p=*n.as_table();auto kind=p["kind"].value_or(std::string{});
    if(kind!="box"&&kind!="cylinder")continue;
    auto b=body(p,1,30);if((kind=="box"&&!b.aligned_box)||(kind=="cylinder"&&b.cylinder_axis<0))return true;
  }return false;
}

void case_builtin_auto_scope(const toml::table &scene) {
  const auto &d=*scene["domain"].as_table(),&m=*scene["mesh"].as_table();
  const auto lo=vector(d,"box_min",{}),hi=vector(d,"box_max",{1,1,1});
  const double span=std::min(hi[0]-lo[0],hi[1]-lo[1]),small=number(m,"surface_size",.08*span),tol=1e-12*span;
  std::vector<Body> bodies;bool ground=false;
  for(const auto &n:*m["parts"].as_array()) {
    const auto &p=*n.as_table();if(p["kind"]=="ground")ground=true;
    else bodies.push_back(body(p,small,30));
  }
  for(const auto &b:bodies)if(ground) {
    const double gap=b.lower[2];
    require(!(gap>tol&&gap<.5*std::min(small,b.size)),b.name+": ground gap below half the local surface_size");
    require(!(std::abs(gap)<=tol&&!b.aligned_box&&b.cylinder_axis!=2),b.name+": curved point/line contact with ground requires gmsh");
  }
  for(std::size_t i=0;i<bodies.size();++i)if(bodies[i].cylinder_axis>=0)for(std::size_t j=0;j<bodies.size();++j)if(i!=j) {
    bool separate=false;
    for(int a=0;a<3;++a)if(a!=bodies[i].cylinder_axis) {
      const double margin=std::max(bodies[i].size,bodies[j].size);
      separate=separate||bodies[i].upper[a]+margin<bodies[j].lower[a]||bodies[j].upper[a]+margin<bodies[i].lower[a];
    }
    require(separate,"cylinder cap extension intersects another body's cutting support");
  }
  for(int a=0;a<3;++a) {
    std::vector<std::pair<double,double>> planes{{lo[a],small},{hi[a],small}};
    if(ground&&a==2)planes.push_back({0,small});
    for(const auto &b:bodies)if(b.aligned_box||b.cylinder_axis==a) {
      planes.push_back({b.lower[a],b.size});planes.push_back({b.upper[a],b.size});
    }
    std::sort(planes.begin(),planes.end());
    for(std::size_t i=1;i<planes.size();++i) {
      const double gap=planes[i].first-planes[i-1].first;
      require(!(gap>tol&&gap<.5*std::min(planes[i].second,planes[i-1].second)),"constraint planes closer than half the local surface_size");
    }
  }
}

RawMesh case_builtin(const toml::table &scene,bool validate_only,bool selecting) {
  const auto &d=*scene["domain"].as_table(),&m=*scene["mesh"].as_table();
  const auto lo=vector(d,"box_min",{0,0,0}),hi=vector(d,"box_max",{1,1,1});
  const double span=std::min(hi[0]-lo[0],hi[1]-lo[1]),small=number(m,"surface_size",.08*span),bulk=number(m,"bulk_size",.25*span);
  const double max_tets=number(m,"max_tets",5000000),growth=number(m,"growth",std::numeric_limits<double>::infinity());
  const double dmin=number(m,"distance_min",0),dmax=number(m,"distance_max",.4*span);
  std::vector<Body>bodies;bool ground=false;int groundmat=2,groundtag=30,conductor=100;
  for(const auto &n:*m["parts"].as_array()) {
    const auto &p=*n.as_table();const auto kind=p["kind"].value_or(std::string{}),model=p["surface_model"].value_or(std::string("insulator"));
    const int tag=model=="conductor"?conductor++:model=="wall"?20:30;
    if(kind=="ground"){ground=true;groundmat=model=="insulator"?p["volume_tag"].value_or(2):0;groundtag=tag;continue;}
    require(kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="box","builtin supports simple bodies and flat ground only");
    auto b=body(p,small,tag);require(b.size>0&&b.size<=bulk,"part.surface_size must be positive and <= bulk_size");
    for(int a=0;a<3;++a)require(b.lower[a]>lo[a]&&b.upper[a]<hi[a],b.name+": body must be strictly inside domain box");
    bodies.push_back(b);
  }
  for(auto &b:bodies)if(ground) {
    require(b.lower[2]>=-1e-12*span,b.name+": builtin bodies must rest on or above ground z=0");
    require(groundtag<100||b.tag<100||b.lower[2]>1e-12*span,b.name+" and the ground: different floating conductors overlap or touch; leave a gap");
    b.extend_ground=std::abs(b.lower[2])<1e-12*span&&(b.kind=="box"||(b.kind=="cylinder"&&b.cylinder_axis!=0&&b.cylinder_axis!=1));
  }
  // Conservative support contract avoids unresolved multi-body junctions. Bounds
  // may overlap for separated rotated bodies; those scenes should use gmsh.
  for(std::size_t i=0;i<bodies.size();++i)for(std::size_t j=0;j<i;++j) {
    bool separate=false;for(int a=0;a<3;++a)separate=separate||bodies[i].upper[a]+1e-12*span<bodies[j].lower[a]||bodies[j].upper[a]+1e-12*span<bodies[i].lower[a];
    require(separate,"builtin body bounding boxes overlap/touch; use gmsh or separate bodies");
  }
  // Planes that differ by rounding are one grid line, and the vertices on it have to meet every body exactly.
  for(int a=0;a<3;++a) {
    std::vector<double *> x;double level=0;if(ground&&a==2)x.push_back(&level);
    for(auto &b:bodies)if(b.aligned_box||b.cylinder_axis==a){x.push_back(&b.lower[a]);x.push_back(&b.upper[a]);}
    std::stable_sort(x.begin(),x.end(),[](const double *p,const double *q){return *p<*q;});
    for(std::size_t i=1;i<x.size();++i)if(*x[i]-*x[i-1]<=1e-12*span)*x[i]=*x[i-1];
    if(ground&&a==2&&level!=0)for(auto p:x)if(*p==level&&p!=&level)*p=0;
  }
  auto grid=background(lo,hi,bodies,small,bulk,dmin,dmax,growth,ground,d,max_tets);
  // The cutting may fail where it has few bricks: between two surfaces, between a body and the box, and across a body.
  // The automatic choice of the generator then makes the whole mesh to find out, and leaves large ones to gmsh.
  // A small mesh takes less than a second, and is made whenever anything is cut.
  bool doubtful=false;
  if(selecting) {
    doubtful=grid.leaves.size()<=20000&&std::any_of(bodies.begin(),bodies.end(),[](const Body &b){return !b.aligned_box||b.extend_ground;});
    for(const auto &b:bodies)if(!b.aligned_box)for(int a=0;a<3;++a)doubtful=doubtful||b.r[a]<b.size||std::min(b.lower[a]-lo[a],hi[a]-b.upper[a])<1.5*b.size;
    for(auto leaf=grid.leaves.begin();!doubtful&&leaf!=grid.leaves.end();++leaf) {
      Key end=leaf->first;for(int a=0;a<3;++a)end[a]+=leaf->second;
      const auto lower=grid.point(leaf->first),upper=grid.point(end),centre=.5*(lower+upper);const double reach=.75*norm(upper-lower);int near=0,cutting=0;
      for(const auto &b:bodies) {
        bool outside=false;for(int a=0;a<3;++a)outside=outside||(a!=b.cylinder_axis&&((centre[a]<b.lower[a]-reach&&!(a==2&&b.extend_ground))||centre[a]>b.upper[a]+reach));
        if(!outside&&b.cut_distance(centre)<reach){++near;cutting+=!b.aligned_box||b.extend_ground;}
      }doubtful=near>1&&cutting>0;
    }
    if(doubtful)require(grid.leaves.size()<=100000,"bodies close to each other, to the box or to their own size, in a large mesh");
    else require(1.6*12*grid.leaves.size()<=max_tets,"builtin mesh exceeds mesh.max_tets"); // surfaces cut a brick into more than twelve
  }
  if(validate_only&&!doubtful)return {};
  RawMesh raw;std::vector<int> color;std::vector<bool> locked;
  auto addpoint=[&](V3 p,int c,bool lock){raw.points.push_back(p);color.push_back(c);locked.push_back(lock);return PetscInt(raw.points.size()-1);};
  // Root planes extend across the box to define topology, but only their local
  // feature footprint constrains coordinates. A distant box cap must not pin
  // an unrelated curved interface to its artificial plane extension.
  auto fixed_planes=[&](V3 p) {
    std::array<bool,3> fixed{};
    for(int a=0;a<3;++a) {
      fixed[a]=p[a]==lo[a]||p[a]==hi[a]||(ground&&a==2&&p[a]==0);
      for(const auto &b:bodies)if((b.aligned_box||b.cylinder_axis==a)&&(p[a]==b.lower[a]||p[a]==b.upper[a])) {
        bool near=true;for(int j=0;j<3;++j)if(j!=a)near=near&&p[j]>=b.lower[j]-2*b.size&&p[j]<=b.upper[j]+2*b.size;
        fixed[a]=fixed[a]||near;
      }
    }return fixed;
  };
  auto constrained=[&](Key k){const auto fixed=fixed_planes(grid.point(k));return fixed[0]||fixed[1]||fixed[2];};
  std::map<Key,PetscInt> vertices,centres,face_centres;
  const auto bricks=grid.ordered();
  for(auto b:bricks)for(int i=0;i<8;++i){auto k=b.key;for(int a=0;a<3;++a)k[a]+=(i>>a&1)*b.width;vertices.emplace(k,0);}
  for(auto &[k,id]:vertices)id=addpoint(grid.point(k),0,constrained(k));
  for(auto b:bricks){auto k=b.key;for(int a=0;a<3;++a)k[a]+=b.width/2;centres[b.key]=addpoint(grid.point(k),1,false);}
  std::vector<int> regions;
  auto addtet=[&](Tet t){if(determinant(t,raw.points)<0)std::swap(t[2],t[3]);V3 p{};for(auto v:t)p=p+.25*raw.points[v];raw.cells.push_back({t,1});regions.push_back(ground&&p[2]<0?-1:0);};
  // BCC tetrahedra have the better shape, need fewer cells where the size
  // changes, and take the cuts of curved surfaces by their short and long
  // edges. Explicit line contacts retain the legacy Kuhn layout; automatic
  // selection routes them to gmsh.
  const bool line_contact=ground&&std::any_of(bodies.begin(),bodies.end(),[&](const Body &b){return b.cylinder_axis>=0&&b.cylinder_axis!=2&&std::abs(b.lower[2])<1e-12*span;});
  const bool bcc=!line_contact;
  if(bcc) {
  for(auto b:bricks)for(int a=0;a<3;++a)for(int side:{0,1}) {
    int u=(a+1)%3,v=(a+2)%3;Key probe=b.key;for(int k=0;k<3;++k)probe[k]+=b.width/2;probe[a]=b.key[a]+(side?b.width:-1);
    const bool outer=probe[a]<0||probe[a]>=grid.extent[a];auto neighbor=outer?Brick{{},0}:grid.locate(probe);
    if(neighbor.width&&(neighbor.width<b.width||(neighbor.width==b.width&&side==0)))continue;
    std::array<Key,4> keys;std::array<PetscInt,4> corners;
    for(int i=0;i<4;++i){auto k=b.key;k[a]+=side*b.width;k[u]+=(i==1||i==2)*b.width;k[v]+=(i>=2)*b.width;keys[i]=k;corners[i]=vertices.at(k);}
    const bool cap=outer||grid.planes[a].count(keys[0][a])||neighbor.width!=b.width;
    PetscInt mid=-1;
    if(cap){auto k=keys[0];k[u]+=b.width/2;k[v]+=b.width/2;auto it=vertices.find(k);mid=it==vertices.end()?addpoint(grid.point(k),2,constrained(k)):it->second;}
    for(int e=0;e<4;++e) {
      Key k{};for(int j=0;j<3;++j)k[j]=(keys[e][j]+keys[(e+1)%4][j])/2;
      std::vector<PetscInt> edgepoints{corners[e]};auto it=vertices.find(k);if(it!=vertices.end())edgepoints.push_back(it->second);edgepoints.push_back(corners[(e+1)%4]);
      for(std::size_t j=1;j<edgepoints.size();++j) {
        if(cap){addtet({centres.at(b.key),mid,edgepoints[j-1],edgepoints[j]});if(neighbor.width)addtet({centres.at(neighbor.key),mid,edgepoints[j-1],edgepoints[j]});}
        else addtet({centres.at(b.key),centres.at(neighbor.key),edgepoints[j-1],edgepoints[j]});
      }
    }
  }
  }else {
  // Regular bricks use six Kuhn tetrahedra. Only bricks with hanging face or
  // edge vertices need a centre and coned transition faces. Each shared quad
  // uses its lexicographically smallest vertex as diagonal endpoint.
  for(auto b:bricks) {
    bool regular=true;
    for(int a=0;a<3;++a)for(int side:{0,1}) {
      Key probe=b.key;for(int k=0;k<3;++k)probe[k]+=b.width/2;probe[a]=b.key[a]+(side?b.width:-1);
      if(probe[a]>=0&&probe[a]<grid.extent[a]&&grid.locate(probe).width<b.width)regular=false;
      int u=(a+1)%3,v=(a+2)%3;
      for(int e=0;e<4;++e){Key k=b.key;k[a]+=side*b.width;k[u]+=(e%2?b.width/2:(e==2?b.width:0));k[v]+=(e%2?(e==3?b.width:0):b.width/2);if(vertices.count(k))regular=false;}
    }
    if(regular) {
      std::array<int,3> order{0,1,2};
      do {auto k=b.key;Tet t{};t[0]=vertices.at(k);for(int j=0;j<3;++j){k[order[j]]+=b.width;t[j+1]=vertices.at(k);}addtet(t);}while(std::next_permutation(order.begin(),order.end()));
      continue;
    }
    for(int a=0;a<3;++a)for(int side:{0,1}) {
      int u=(a+1)%3,v=(a+2)%3;Key probe=b.key;for(int k=0;k<3;++k)probe[k]+=b.width/2;probe[a]=b.key[a]+(side?b.width:-1);
      const bool outer=probe[a]<0||probe[a]>=grid.extent[a];auto neighbor=outer?Brick{{},0}:grid.locate(probe);
      const int parts=neighbor.width&&neighbor.width<b.width?2:1,w=b.width/parts;
      for(int i=0;i<parts;++i)for(int j=0;j<parts;++j) {
        Key base=b.key;base[a]+=side*b.width;base[u]+=i*w;base[v]+=j*w;
        std::array<Key,4> keys;std::array<PetscInt,4> corners;
        for(int e=0;e<4;++e){auto k=base;k[u]+=(e==1||e==2)*w;k[v]+=(e>=2)*w;keys[e]=k;corners[e]=vertices.at(k);}
        std::vector<PetscInt> polygon;
        for(int e=0;e<4;++e){polygon.push_back(corners[e]);Key k{};for(int d=0;d<3;++d)k[d]=(keys[e][d]+keys[(e+1)%4][d])/2;auto it=vertices.find(k);if(it!=vertices.end())polygon.push_back(it->second);}
        auto centre=centres.at(b.key);
        if(polygon.size()==4) {
          auto start=std::min_element(polygon.begin(),polygon.end());std::rotate(polygon.begin(),start,polygon.end());
          addtet({centre,polygon[0],polygon[1],polygon[2]});addtet({centre,polygon[0],polygon[2],polygon[3]});
        }else {
          auto k=base;k[u]+=w/2;k[v]+=w/2;auto it=vertices.find(k);
          PetscInt mid;
          if(it!=vertices.end())mid=it->second;
          else {auto f=face_centres.find(k);if(f!=face_centres.end())mid=f->second;else {mid=addpoint(grid.point(k),2,constrained(k));face_centres.emplace(k,mid);}}
          for(std::size_t e=0;e<polygon.size();++e)addtet({centre,mid,polygon[e],polygon[(e+1)%polygon.size()]});
        }
      }
    }
  }
  }
  require(raw.cells.size()<=max_tets,"builtin background exceeds mesh.max_tets");
  const auto original=raw.points;
  std::vector<int> vertex_body(original.size(),-1);
  for(std::size_t bi=0;bi<bodies.size();++bi) {
    const auto &b=bodies[bi];std::vector<int> signs(raw.points.size());
    // value() divides by the half widths: the rounding of the coordinates, and the planes that place() takes as one, grow in it for a small body.
    double zero=1e-12*span;for(int a=0;a<3;++a)zero=std::max(zero,8*std::numeric_limits<double>::epsilon()*std::max(std::abs(lo[a]),std::abs(hi[a])));
    zero=std::max(2e-13,zero/std::min({b.r[0],b.r[1],b.r[2]}));
    for(std::size_t i=0;i<raw.points.size();++i){double f=b.value(raw.points[i]);signs[i]=std::abs(f)<zero?0:f<0?-1:1;}
    struct Cut {V3 p;double t;};std::map<Edge,Cut> intersections;
    for(const auto &cell:raw.cells)for(auto e:edges) {
      const auto key=edge(cell.v[e[0]],cell.v[e[1]]);
      if(signs[key[0]]*signs[key[1]]>=0||intersections.count(key))continue;
      require(key[1]<PetscInt(original.size()),"builtin bodies are too close to resolve; reduce surface_size");
      require(vertex_body[key[0]]<0&&vertex_body[key[1]]<0,"builtin snapping supports overlap; reduce surface_size or use gmsh");
      double low=0,high=1;const auto p=original[key[0]],q=original[key[1]];
      for(int iter=0;iter<48;++iter){double mid=.5*(low+high);if((b.value(p+mid*(q-p))<0)==(signs[key[0]]<0))low=mid;else high=mid;}
      const double t=.5*(low+high);intersections.emplace(key,Cut{p+t*(q-p),t});
    }
    std::vector<std::vector<Edge>> incident(original.size());for(auto &[e,c]:intersections){incident[e[0]].push_back(e);incident[e[1]].push_back(e);}
    for(std::size_t i=0;i<original.size();++i) {
      double best=std::numeric_limits<double>::infinity();const Cut *selected=nullptr;
      for(auto e:incident[i])if(signs[e[0]]*signs[e[1]]<0) {
        auto &c=intersections.at(e);const double t=PetscInt(i)==e[0]?c.t:1-c.t;
        if(locked[i]) {
          bool allowed=true;
          const auto fixed=fixed_planes(original[i]);
          for(int a=0;a<3;++a)if(fixed[a])allowed=allowed&&c.p[a]==original[i][a];
          if(!allowed)continue;
        }
        const double alpha=color[e[0]]==color[e[1]]?alpha_long:alpha_short;
        const double distance=norm(c.p-original[i]);if(t<alpha&&distance<best){best=distance;selected=&c;}
      }
      if(selected){raw.points[i]=selected->p;signs[i]=0;}
    }
    for(std::size_t i=0;i<original.size();++i)if(signs[i]==0)vertex_body[i]=int(bi);
    std::map<Edge,PetscInt> cuts;
    for(auto &[e,c]:intersections)if(signs[e[0]]*signs[e[1]]<0){cuts[e]=raw.points.size();raw.points.push_back(c.p);signs.push_back(0);vertex_body.push_back(int(bi));}
    Cutter cutter{{},original,color,raw.points,signs,cuts,bcc};
    std::vector<RawCell> cells;std::vector<int> nextregions;cells.reserve(raw.cells.size()+4*cuts.size());nextregions.reserve(cells.capacity());
    for(std::size_t ci=0;ci<raw.cells.size();++ci) {
      const auto t=raw.cells[ci].v;bool positive=false,negative=false;for(auto v:t){positive=positive||signs[v]>0;negative=negative||signs[v]<0;}
      auto emit=[&](const Tet &tet){bool inside=false,outside=false;for(auto v:tet){inside=inside||signs[v]<0;outside=outside||signs[v]>0;}if(!inside&&!outside){V3 p{};for(auto v:tet)p=p+.25*raw.points[v];inside=b.value(p)<0;}
        require(!inside||regions[ci]==0||regions[ci]==-1,"builtin bodies overlap");
        if(b.cylinder_axis>=0){double x=0;for(auto v:tet)x+=.25*raw.points[v][b.cylinder_axis];inside=inside&&x>b.lower[b.cylinder_axis]&&x<b.upper[b.cylinder_axis];}
        const int region=regions[ci]==-1?-1:inside?int(bi)+1:regions[ci];cells.push_back({tet,1});nextregions.push_back(region);};
      if(positive&&negative){require(regions[ci]<=0,"builtin cannot cut a previously cut body; refine or use gmsh");for(auto out:cutter.split(t))emit(out);}else emit(t);
    }
    raw.cells=std::move(cells);regions=std::move(nextregions);
    require(raw.cells.size()<=max_tets,"builtin cut mesh exceeds mesh.max_tets");
  }
  auto material=[&](int region){return region==-1?groundmat:region==0?1:bodies[region-1].material;};
  auto tag=[&](int region){return region==-1?groundtag:bodies[region-1].tag;};
  for(std::size_t i=0;i<bodies.size();++i)
    require(std::find(regions.begin(),regions.end(),int(i)+1)!=regions.end(),bodies[i].name+": body unresolved; reduce surface_size");
  // Deterministic max-min smoothing. Interface points remain on their analytic
  // surface; plane points move tangentially, and the outer box is fixed (also
  // preserving periodic pairing). Every accepted move improves the worst
  // incident dihedral, including cells inside conductor holes.
  auto quality=[&](const Tet &t) {
    if(determinant(t,raw.points)<=0)return -1.;
    std::array<V3,4> n{};
    for(int i=0;i<4;++i){int a=(i+1)%4,b=(i+2)%4,c=(i+3)%4;n[i]=cross(raw.points[t[b]]-raw.points[t[a]],raw.points[t[c]]-raw.points[t[a]]);const double len=norm(n[i]);if(len==0)return -1.;n[i]=(1/len)*n[i];}
    double worst=0;for(int i=0;i<4;++i)for(int j=0;j<i;++j)worst=std::max(worst,std::abs(dot(n[i],n[j])));
    return 1-worst;
  };
  const auto reference_points=raw.points;
  std::vector<std::vector<std::size_t>> star(raw.points.size());
  std::vector<double> scores(raw.cells.size());
  for(std::size_t i=0;i<raw.cells.size();++i){scores[i]=quality(raw.cells[i].v);for(auto v:raw.cells[i].v)if(v<PetscInt(star.size()))star[v].push_back(i);}
  const double target=1-std::cos(16*ps::pi/180);
  for(int pass=0;pass<8;++pass) {
    bool changed=false;
    for(std::size_t v=0;v<reference_points.size();++v) {
      if(star[v].empty())continue;
      if(vertex_body[v]>=0) {
        const auto &b=bodies[vertex_body[v]];int a=b.cylinder_axis;
        if(a<0||(reference_points[v][a]>=b.lower[a]&&reference_points[v][a]<=b.upper[a]))continue;
      }
      bool outer=false;const auto fixed=fixed_planes(reference_points[v]);
      for(int a=0;a<3;++a)outer=outer||reference_points[v][a]==lo[a]||reference_points[v][a]==hi[a];
      if(outer)continue;
      double best=1;for(auto i:star[v])best=std::min(best,scores[i]);if(best>=target)continue;
      const auto start=raw.points[v];V3 mean{};double length=std::numeric_limits<double>::infinity();int count=0;
      for(auto i:star[v])for(auto u:raw.cells[i].v)if(u!=PetscInt(v)){mean=mean+raw.points[u];++count;length=std::min(length,norm(raw.points[u]-start));}
      mean=(1./count)*mean;V3 selected=start;
      for(int candidate=0;candidate<7;++candidate) {
        V3 p=start;
        if(candidate==0)p=.5*(start+mean);
        else p[(candidate-1)/2]+=(candidate%2?1:-1)*length*(pass<4?.15:.075);
        for(int a=0;a<3;++a)if(fixed[a])p[a]=start[a];raw.points[v]=p;
        double score=1;for(auto i:star[v]){score=std::min(score,quality(raw.cells[i].v));if(score<=best+1e-10)break;}
        if(score>best+1e-10){best=score;selected=p;changed=true;}
      }
      raw.points[v]=selected;for(auto i:star[v])scores[i]=quality(raw.cells[i].v);
    }
    if(!changed)break;
  }
  // Sort all faces once. This independently checks stencil conformity, handles
  // conductor holes, and only publishes tags where material regions differ.
  struct Record {Tri f;std::size_t cell;};std::vector<Record> records;records.reserve(4*raw.cells.size());
  double minimum=180,maximum=0;
  for(std::size_t i=0;i<raw.cells.size();++i) {
    const auto &t=raw.cells[i].v;require(determinant(t,raw.points)>0,"builtin inverted element");
    if(material(regions[i])){const auto q=angles(t,raw.points);minimum=std::min(minimum,q.first);maximum=std::max(maximum,q.second);}
    for(int j=0;j<4;++j)records.push_back({face(t,j),i});
  }
  if(minimum<angle_floor||maximum>angle_ceiling){std::ostringstream e;e<<"builtin quality bound failed: dihedral ["<<minimum<<", "<<maximum<<"] degrees; require ["<<angle_floor<<", "<<angle_ceiling<<"]. Refine surface_size or use gmsh.";throw std::runtime_error(e.str());}
  std::sort(records.begin(),records.end(),[](const Record&a,const Record&b){return a.f<b.f;});
  std::array<bool,3> periodic{};if(auto axes=d["periodic_axes"].as_array())for(auto &v:*axes)periodic[std::string("xyz").find(v.value_or(std::string{}))]=true;
  for(std::size_t i=0;i<records.size();) {
    std::size_t end=i+1;while(end<records.size()&&records[end].f==records[i].f)++end;require(end-i<=2,"builtin nonmanifold face");
    auto f=records[i].f;const int a=regions[records[i].cell];
    if(end-i==2) {
      const auto normal=cross(raw.points[f[1]]-raw.points[f[0]],raw.points[f[2]]-raw.points[f[0]]);
      auto side=[&](std::size_t cell) {
        for(auto v:raw.cells[cell].v)if(std::find(f.begin(),f.end(),v)==f.end())return dot(normal,raw.points[v]-raw.points[f[0]]);
        throw std::runtime_error("builtin invalid face incidence");
      };
      const double sa=side(records[i].cell),sb=side(records[i+1].cell);
      require(sa!=0&&sb!=0&&(sa<0)!=(sb<0),"builtin overlapping cells at a shared face");
      const int b=regions[records[i+1].cell];
      // Hole, plasma and solid; two dielectrics in contact have no surface.
      const auto phase=[](int m){return std::min(m,2);};
      if(a!=b&&phase(material(a))!=phase(material(b)))raw.faces[f]=tag(a==0?b:b==0?a:material(a)==0?a:b);
    }else {
      int axis=-1,side=0;for(int k=0;k<3;++k)for(int s=0;s<2;++s){const double x=s?hi[k]:lo[k];if(raw.points[f[0]][k]==x&&raw.points[f[1]][k]==x&&raw.points[f[2]][k]==x){axis=k;side=s;}}
      require(axis>=0,"builtin interior crack: unmatched face");
      if(material(a)&&!periodic[axis])raw.faces[f]=exterior_tag(d,m,axis,side);
    }i=end;
  }
  std::vector<RawCell> kept;kept.reserve(raw.cells.size());for(std::size_t i=0;i<raw.cells.size();++i)if(int mat=material(regions[i])){auto c=raw.cells[i];c.material=mat;kept.push_back(c);}raw.cells=std::move(kept);
  std::vector<PetscInt> remap(raw.points.size(),-1);for(auto &c:raw.cells)for(auto v:c.v)remap[v]=0;
  std::vector<V3> used;for(std::size_t i=0;i<raw.points.size();++i)if(remap[i]==0){remap[i]=used.size();used.push_back(raw.points[i]);}
  for(auto &c:raw.cells)for(auto &v:c.v)v=remap[v];std::map<Tri,int> faces;
  for(auto &[f,t]:raw.faces){auto key=f;for(auto &v:key){v=remap[v];require(v>=0,"builtin orphan boundary");}faces[key]=t;}raw.points=std::move(used);raw.faces=std::move(faces);
  require(!raw.cells.empty(),"builtin produced empty mesh");return raw;
}
} // namespace ps
