#include "case_internal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>

namespace ps {
namespace {
using Edge=std::array<PetscInt,2>;
using Tri=std::array<PetscInt,3>;
using Tet=std::array<PetscInt,4>;
constexpr double pi=3.14159265358979323846;
// Double-sided safe warping parameters of Labelle & Shewchuk (2007), Table 1.
// The graded/capped grid below is checked explicitly; we do NOT transfer the
// paper's uniform BCC proof to this variant.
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
  double size=0;
  int material=2,tag=30;
  bool extend_ground=false;
  double value(V3 p)const {
    // For a planar body/ground contact, continue the footprint through the
    // ground. Both sides of z=0 then receive identical cuts; ground cells keep
    // their own material. The exposed ground remains exactly planar.
    if(extend_ground&&p[2]<=0)p[2]=1e-9*std::min({r[0],r[1],r[2]});
    p=p-center;V3 q{};
    for(int a=0;a<3;++a)q[a]=dot(rotation[a],p)/r[a];
    if(kind=="box")return std::max({std::abs(q[0]),std::abs(q[1]),std::abs(q[2])})-1;
    if(kind=="cylinder")return std::max(std::hypot(q[0],q[1]),std::abs(q[2]))-1;
    return norm(q)-1;
  }
};
Body body(const toml::table &p,double size,int tag) {
  Body b;b.kind=p["kind"].value_or(std::string{});b.name=p["name"].value_or(std::string{});
  b.center=vector(p,"center",{});b.size=number(p,"surface_size",size);
  const auto model=p["surface_model"].value_or(std::string("insulator"));
  b.material=model=="insulator"?2:0;b.tag=model=="insulator"?30:model=="wall"?20:tag;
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
  for(int a=0;a<3;++a) {
    V3 v{b.r[0]*b.rotation[0][a],b.r[1]*b.rotation[1][a],b.r[2]*b.rotation[2][a]};
    const double extent=b.kind=="box"?std::abs(v[0])+std::abs(v[1])+std::abs(v[2]):b.kind=="cylinder"?std::hypot(v[0],v[1])+std::abs(v[2]):norm(v);
    b.lower[a]=b.center[a]-extent;b.upper[a]=b.center[a]+extent;
  }
  return b;
}
// Equidistribute the integral of 1/h along each axis. The sizing function is
// Lipschitz-limited by log(growth), preventing abrupt transitions. Projected
// body bands deliberately over-refine: no octree hanging-node machinery.
std::vector<double> axis(double lo,double hi,int a,const std::vector<Body>& bodies,
                         double small,double bulk,double dmin,double dmax,double growth,bool ground) {
  auto h=[&](double x) {
    double result=bulk;
    for(const auto &b:bodies) {
      const double distance=std::max({b.lower[a]-x,x-b.upper[a],0.});
      const double slope=std::min((bulk-b.size)/(dmax-dmin),.8*std::log(growth));
      result=std::min(result,b.size+slope*std::max(0.,distance-dmin));
    }
    if(ground) {
      // Ground requires a fine tangential grid as well as fine z layers.
      const double slope=std::min((bulk-small)/(dmax-dmin),.8*std::log(growth));
      result=std::min(result,a<2?small:small+slope*std::max(0.,std::abs(x)-dmin));
    }
    return std::min(bulk,result);
  };
  double finest=small;for(auto &b:bodies)finest=std::min(finest,b.size);
  require((hi-lo)/finest<1e6,"builtin axis too large for surface_size");
  const int samples=std::max(16,int(std::ceil(16*(hi-lo)/finest)));
  std::vector<double> metric(samples+1);const double dx=(hi-lo)/samples;
  for(int i=1;i<=samples;++i)metric[i]=metric[i-1]+dx/h(lo+(i-.5)*dx);
  const int n=std::max(1,int(std::ceil(metric.back())));std::vector<double> out(n+1);out.front()=lo;out.back()=hi;
  for(int i=1;i<n;++i) {
    const double target=metric.back()*i/n;auto it=std::lower_bound(metric.begin(),metric.end(),target);const int j=it-metric.begin();
    out[i]=lo+dx*(j-1+(target-metric[j-1])/(metric[j]-metric[j-1]));
  }
  return out;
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
// BCC stencils; enumerate up to three tetrahedra once per sign/diagonal pattern.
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

RawMesh case_builtin(const toml::table &scene,bool validate_only) {
  const auto &d=*scene["domain"].as_table(),&m=*scene["mesh"].as_table();
  const auto lo=vector(d,"box_min",{0,0,0}),hi=vector(d,"box_max",{1,1,1});
  const double span=std::min(hi[0]-lo[0],hi[1]-lo[1]),small=number(m,"surface_size",.08*span),bulk=number(m,"bulk_size",.25*span);
  const double max_tets=number(m,"max_tets",5000000),growth=number(m,"growth",1.1);
  const double dmin=number(m,"distance_min",0),dmax=number(m,"distance_max",.4*span);
  std::vector<Body>bodies;bool ground=false;int groundmat=2,groundtag=30,conductor=100;
  for(const auto &n:*m["parts"].as_array()) {
    const auto &p=*n.as_table();const auto kind=p["kind"].value_or(std::string{}),model=p["surface_model"].value_or(std::string("insulator"));
    const int tag=model=="conductor"?conductor++:model=="wall"?20:30;
    if(kind=="ground"){ground=true;groundmat=model=="insulator"?2:0;groundtag=tag;continue;}
    require(kind=="sphere"||kind=="ellipsoid"||kind=="cylinder"||kind=="box","builtin supports simple bodies and flat ground only");
    auto b=body(p,small,tag);require(b.size>0&&b.size<=bulk,"part.surface_size must be positive and <= bulk_size");
    for(int a=0;a<3;++a)require(b.lower[a]>lo[a]&&b.upper[a]<hi[a],b.name+": body must be strictly inside domain box");
    bodies.push_back(b);
  }
  for(auto &b:bodies)if(ground) {
    require(b.lower[2]>=-1e-12*span,b.name+": builtin bodies must rest on or above ground z=0");
    b.extend_ground=std::abs(b.lower[2])<1e-12*span&&(b.kind=="box"||b.kind=="cylinder");
  }
  // Conservative support contract avoids unresolved multi-body junctions. Bounds
  // may overlap for separated rotated bodies; those scenes should use gmsh.
  for(std::size_t i=0;i<bodies.size();++i)for(std::size_t j=0;j<i;++j) {
    bool separate=false;for(int a=0;a<3;++a)separate=separate||bodies[i].upper[a]<bodies[j].lower[a]||bodies[j].upper[a]<bodies[i].lower[a];
    require(separate,"builtin body bounding boxes overlap/touch; use gmsh or separate bodies");
  }
  std::array<std::vector<double>,3> coordinates;
  for(int a=0;a<3;++a) {
    if(a==2&&ground) {
      coordinates[a]=axis(lo[a],0,a,bodies,small,bulk,dmin,dmax,growth,ground);
      auto upper=axis(0,hi[a],a,bodies,small,bulk,dmin,dmax,growth,ground);coordinates[a].insert(coordinates[a].end(),upper.begin()+1,upper.end());
    }else coordinates[a]=axis(lo[a],hi[a],a,bodies,small,bulk,dmin,dmax,growth,ground);
  }
  std::array<std::size_t,3> n{};for(int a=0;a<3;++a)n[a]=coordinates[a].size()-1;
  const double estimate=12.*n[0]*n[1]*n[2]+4.*(n[0]*n[1]+n[0]*n[2]+n[1]*n[2])+(ground?4.*n[0]*n[1]:0.);
  require(is_finite(estimate)&&estimate<=max_tets,"builtin background exceeds mesh.max_tets; increase sizes or limit");
  if(validate_only)return {};
  RawMesh raw;std::vector<int> color;std::vector<bool> locked;
  auto addpoint=[&](V3 p,int c,bool lock){raw.points.push_back(p);color.push_back(c);locked.push_back(lock);return PetscInt(raw.points.size()-1);};
  auto vertex=[&](std::size_t i,std::size_t j,std::size_t k){return PetscInt(i+(n[0]+1)*(j+(n[1]+1)*k));};
  for(std::size_t k=0;k<=n[2];++k)for(std::size_t j=0;j<=n[1];++j)for(std::size_t i=0;i<=n[0];++i)
    addpoint({coordinates[0][i],coordinates[1][j],coordinates[2][k]},0,i==0||j==0||k==0||i==n[0]||j==n[1]||k==n[2]||(ground&&coordinates[2][k]==0));
  const PetscInt offset=raw.points.size();auto center=[&](std::size_t i,std::size_t j,std::size_t k){return offset+PetscInt(i+n[0]*(j+n[1]*k));};
  for(std::size_t k=0;k<n[2];++k)for(std::size_t j=0;j<n[1];++j)for(std::size_t i=0;i<n[0];++i)
    addpoint({.5*(coordinates[0][i]+coordinates[0][i+1]),.5*(coordinates[1][j]+coordinates[1][j+1]),.5*(coordinates[2][k]+coordinates[2][k+1])},1,false);
  std::vector<int> regions;
  auto addtet=[&](Tet t){if(determinant(t,raw.points)<0)std::swap(t[2],t[3]);V3 p{};for(auto v:t)p=p+.25*raw.points[v];raw.cells.push_back({t,1});regions.push_back(ground&&p[2]<0?-1:0);};
  for(int a=0;a<3;++a) {
    const int u=(a+1)%3,v=(a+2)%3;
    for(std::size_t plane=0;plane<=n[a];++plane)for(std::size_t j=0;j<n[u];++j)for(std::size_t k=0;k<n[v];++k) {
      std::array<std::size_t,3> q{};q[a]=plane;q[u]=j;q[v]=k;std::array<PetscInt,4> corners{};
      for(int c=0;c<4;++c){auto r=q;r[u]+=(c==1||c==2);r[v]+=(c>=2);corners[c]=vertex(r[0],r[1],r[2]);}
      auto l=q,r=q;if(plane)l[a]=plane-1;
      const bool cap=plane==0||plane==n[a]||(ground&&a==2&&coordinates[a][plane]==0);
      if(cap) {
        V3 p{};for(auto c:corners)p=p+.25*raw.points[c];p[a]=coordinates[a][plane];const auto mid=addpoint(p,2,true);
        for(int e=0;e<4;++e){if(plane)addtet({center(l[0],l[1],l[2]),mid,corners[e],corners[(e+1)%4]});if(plane<n[a])addtet({center(r[0],r[1],r[2]),mid,corners[e],corners[(e+1)%4]});}
      }else for(int e=0;e<4;++e)addtet({center(l[0],l[1],l[2]),center(r[0],r[1],r[2]),corners[e],corners[(e+1)%4]});
    }
  }
  const auto original=raw.points;
  std::vector<int> vertex_body(original.size(),-1);
  for(std::size_t bi=0;bi<bodies.size();++bi) {
    const auto &b=bodies[bi];std::vector<int> signs(raw.points.size());
    for(std::size_t i=0;i<raw.points.size();++i){double f=b.value(raw.points[i]);signs[i]=std::abs(f)<2e-13?0:f<0?-1:1;}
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
          for(int a=0;a<3;++a)if(original[i][a]==lo[a]||original[i][a]==hi[a]||(ground&&a==2&&original[i][a]==0))
            allowed=allowed&&c.p[a]==original[i][a];
          if(!allowed)continue;
        }
        const double alpha=color[e[0]]==color[e[1]]?alpha_long:alpha_short;
        const double distance=norm(c.p-original[i]);if(t<alpha&&distance<best){best=distance;selected=&c;}
      }
      if(selected){raw.points[i]=selected->p;signs[i]=0;}
    }
    for(std::size_t i=0;i<original.size();++i)if(signs[i]==0)vertex_body[i]=int(bi);
    std::map<Edge,PetscInt> cuts;
    for(auto &[e,c]:intersections)if(signs[e[0]]*signs[e[1]]<0){cuts[e]=raw.points.size();raw.points.push_back(c.p);signs.push_back(0);}
    Cutter cutter{{},original,color,raw.points,signs,cuts};
    std::vector<RawCell> cells;std::vector<int> nextregions;cells.reserve(raw.cells.size()+4*cuts.size());nextregions.reserve(cells.capacity());
    for(std::size_t ci=0;ci<raw.cells.size();++ci) {
      const auto t=raw.cells[ci].v;bool positive=false,negative=false;for(auto v:t){positive=positive||signs[v]>0;negative=negative||signs[v]<0;}
      auto emit=[&](const Tet &tet){bool inside=false,outside=false;for(auto v:tet){inside=inside||signs[v]<0;outside=outside||signs[v]>0;}if(!inside&&!outside){V3 p{};for(auto v:tet)p=p+.25*raw.points[v];inside=b.value(p)<0;}
        require(!inside||regions[ci]==0||regions[ci]==-1,"builtin bodies overlap");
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
      if(a!=b&&material(a)!=material(b)&&(material(a)||material(b)))raw.faces[f]=tag(a==0?b:b==0?a:material(a)==0?a:b);
    }else {
      int axis=-1,side=0;for(int k=0;k<3;++k)for(int s=0;s<2;++s){const double x=s?hi[k]:lo[k];if(raw.points[f[0]][k]==x&&raw.points[f[1]][k]==x&&raw.points[f[2]][k]==x){axis=k;side=s;}}
      require(axis>=0,"builtin interior crack: unmatched face");
      if(material(a)&&!periodic[axis]) {
        const auto model=m["boundary_models"][axis<2?"sides":side?"top":"bottom"].value_or(std::string{});
        raw.faces[f]=model=="open"?50:model=="wall"?20:d["boundary"]=="open"?50:axis<2?20:side?11:10;
      }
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
