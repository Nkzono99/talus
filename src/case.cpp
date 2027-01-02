#include "talus/case.hpp"
#include "talus/data_export.hpp"
#include "talus/options.hpp"
#include "case_internal.hpp"
#include <iostream>
#include <regex>
#include <openssl/sha.h>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <set>

namespace ps {
namespace {
constexpr double qe=1.602176634e-19, me=9.1093837015e-31, eps0=8.8541878128e-12;
std::string number(double x) { require(is_finite(x),"Nonfinite case value");std::ostringstream o;o<<std::setprecision(17)<<x;return o.str(); }
std::string read_file(const std::string &p) {std::ifstream f(p,std::ios::binary);require(bool(f),"Cannot read "+p);return {std::istreambuf_iterator<char>(f),{}};}
std::vector<std::string> split(const std::string &s,char sep='.') {std::vector<std::string> r;std::istringstream in(s);std::string v;while(std::getline(in,v,sep))r.push_back(v);return r;}
std::string substitute(std::string s,const std::string &what,const std::string &value) {const auto p=s.find(what);if(p!=std::string::npos)s.replace(p,what.size(),value);return s;}
bool match(const std::string &pattern,const std::string &path,std::string &index) {
  const auto a=split(pattern),b=split(path);if(a.size()!=b.size())return false;
  for(std::size_t i=0;i<a.size();++i) {if(a[i]=="<i>"||a[i]=="<name>") {index=b[i];if(a[i]=="<i>"&&b[i].find_first_not_of("0123456789")!=std::string::npos)return false;}else if(a[i]!=b[i])return false;}return true;
}
double numeric(const toml::node &n,const std::string &key) {const auto v=n.value<double>();require(v&&is_finite(*v),key+": expected finite number (units belong in the key)");return *v;}
std::string string_value(const toml::node &n,const std::string &key) {auto v=n.value<std::string>();require(bool(v)&&!v->empty(),key+": expected nonempty string");return *v;}
std::string petsc_value(const toml::node &n,const OptionSpec &s,double factor,const std::string &key) {
  const std::string type=s.type;
  if(type=="string") {auto text=string_value(n,key);require(text.find_first_of("\n\r\"")==std::string::npos,key+": newline/quote is unsupported in an option string");return text;}
  if(type=="bool") {auto v=n.value<bool>();require(bool(v),key+": expected boolean");return *v?"true":"false";}
  if(type=="int") {auto v=n.value<int64_t>();require(bool(v)&&*v>=std::numeric_limits<int>::min()&&*v<=std::numeric_limits<int>::max(),key+": expected 32-bit integer");return std::to_string(*v);}
  if(type=="real")return number(numeric(n,key)/factor);
  auto a=n.as_array();
  if(type=="vector" && std::string(s.unit)=="temperature" && !a) {auto v=number(numeric(n,key)/factor);return v+","+v+","+v;}
  require(a && (type!="vector"||a->size()==3),key+": expected numeric array"+(type=="vector"?" of length 3":""));
  std::string result;
  for(const auto &v:*a) {if(!result.empty())result+=",";
    if(type=="ints") {auto i=v.value<int64_t>();require(bool(i),key+": expected integer array");result+=std::to_string(*i);}
    else result+=number(numeric(v,key)/factor);
  }
  require(!result.empty(),key+": array must not be empty");return result;
}
std::string canonical(const toml::node &n) {
  // Type-marked, length-delimited UTF-8; doubles use IEEE-754 hexadecimal text.
  if(auto t=n.as_table()) {std::string s="{";for(const auto &[k,v]:*t)s+=std::to_string(k.str().size())+":"+std::string(k.str())+canonical(v);return s+"}";}
  if(auto a=n.as_array()) {std::string s="[";for(const auto &v:*a)s+=canonical(v);return s+"]";}
  if(auto b=n.value<bool>())return *b?"b1;":"b0;";
  if(auto s=n.value<std::string>())return "s"+std::to_string(s->size())+":"+*s;
  if(auto i=n.value<int64_t>();n.is_integer()&&i)return "i"+std::to_string(*i)+";";
  auto x=n.value<double>();require(bool(x)&&is_finite(*x),"Unsupported/nonfinite geometry value");
  std::ostringstream o;o<<"f"<<std::hexfloat<<*x<<";";return o.str();
}
void flatten(const toml::node &n,const std::string &p,std::map<std::string,const toml::node *> &out) {
  if(p=="memo"||p.rfind("memo.",0)==0)return;
  if(auto t=n.as_table()) {if(t->empty()&&!p.empty())out[p]=&n;for(const auto &[k,v]:*t)flatten(v,p.empty()?std::string(k.str()):p+"."+std::string(k.str()),out);}
  else if(auto a=n.as_array();a&&!a->empty()&&a->front().is_table()) {for(std::size_t i=0;i<a->size();++i)flatten((*a)[i],p+"."+std::to_string(i),out);}
  else out[p]=&n;
}
}
namespace {
std::string export_json(const toml::table &root) {
  const auto node=root.get("export");if(!node)return {};
  require(node->is_table(),"[export] must be a table");
  std::ostringstream out;out<<toml::json_formatter(*node->as_table());return out.str();
}
}
std::string export_settings(const std::string &path) {
  if(!std::ifstream(path))return {};
  try {return export_json(toml::parse(read_file(path),path));}catch(const toml::parse_error &) {return {};}
}
std::string sha256(const std::string &text) {unsigned char hash[SHA256_DIGEST_LENGTH];SHA256(reinterpret_cast<const unsigned char *>(text.data()),text.size(),hash);std::ostringstream o;for(auto b:hash)o<<std::hex<<std::setw(2)<<std::setfill('0')<<int(b);return o.str();}
std::string file_sha256(const std::string &p) {std::ifstream f(p,std::ios::binary);require(bool(f),"Cannot hash "+p);SHA256_CTX c;SHA256_Init(&c);char buf[65536];while(f.read(buf,sizeof(buf))||f.gcount())SHA256_Update(&c,buf,f.gcount());unsigned char h[32];SHA256_Final(h,&c);std::ostringstream o;for(auto b:h)o<<std::hex<<std::setw(2)<<std::setfill('0')<<int(b);return o.str();}
CaseUnits::CaseUnits(double n,double t):density_m3(n),temperature_ev(t) {
  scales={{"none",1},{"steps",1},{"species_charge",qe},{"mass",me},{"mass_me",1}};
  if(n==0&&t==0)return;
  require(is_finite(n)&&n>0&&is_finite(t)&&t>0,"normalization density/temperature must be finite and positive");
  const double length=std::sqrt(eps0*t/(n*qe)),time=std::sqrt(eps0*me/(n*qe*qe)),velocity=length/time,charge=qe*n*std::pow(length,3);
  scales.insert({{"length",length},{"volume",std::pow(length,3)},{"time",time},{"velocity",velocity},{"potential",t},{"temperature",t},
    {"electric_field",t/length},{"charge",charge},{"surface_charge_density",charge/(length*length)},
    {"current",charge/time},{"current_density",charge/(time*length*length)},
    {"energy",n*std::pow(length,3)*qe*t},{"particle_energy",qe*t},{"density",n},
    {"number_flux",n*velocity},{"weight",n*std::pow(length,3)},{"magnetic",me/(qe*time)},
    {"conductivity",eps0/time},{"surface_conductivity",eps0*length/time}});
  for(const auto &e:scales)require(is_finite(e.second)&&e.second>0,"Invalid normalization scale "+e.first);
}
double CaseUnits::factor(const std::string &u)const {auto it=scales.find(u);require(it!=scales.end(),"Physical values require [normalization] number_density_cm3 (or number_density_m3) and temperature_ev");return it->second;}

namespace {
const OptionSpec *key_spec(const std::string &key, bool &physical, std::string &index) {
  for (const auto &s:option_registry()) {
    if (*s.key && match(s.key,key,index)) {physical=false;return &s;}
    for (const auto &p:split(s.physical,','))
      if (match(p,key,index)) {physical=true;return &s;}
  }
  return nullptr;
}
double unit_factor(const CaseUnits &u,const OptionSpec &s,const std::string &key) {
  if(key.size()>=4 && key.substr(key.size()-4)=="_amu")return me/1.66053906660e-27;
  double f=u.factor(s.unit);
  if(key.size()>=4 && key.substr(key.size()-4)=="_cm3")f/=1e6;
  return f;
}
void convert_geometry(toml::table &t,const std::string &path,const CaseUnits &units) {
  std::vector<std::string> erase;
  toml::table additions;
  for(auto &[key,node]:t) {
    const std::string name(key.str()),full=path+"."+name;
    if(auto sub=node.as_table()) {
      bool known=false;
      for(const auto &spec:option_registry()) {
        std::string pattern=spec.key,index;
        while(!pattern.empty()) {if(match(pattern,full,index)){known=true;break;}auto pos=pattern.rfind('.');if(pos==std::string::npos)break;pattern.resize(pos);}
      }
      require(known,"Unknown case table: "+full);convert_geometry(*sub,full,units);
    }
    else if(auto array=node.as_array();array&&!array->empty()&&array->front().is_table()) {
      for(std::size_t i=0;i<array->size();++i) {
        require((*array)[i].is_table(),full+": expected an array of tables");
        convert_geometry(*(*array)[i].as_table(),full+"."+std::to_string(i),units);
      }
    } else {
      bool physical=false;std::string index;
      auto s=key_spec(full,physical,index);
      require(s, "Unknown case key: "+full);
      // Validate normalized as well as physical geometry values.
      if(std::string(s->type)=="strings") {
        require(node.is_array(),full+": expected array of strings");
        for(auto &v:*node.as_array())string_value(v,full);
      } else petsc_value(node,*s,1,full);
      if(physical) {
        auto base=split(s->key).back();
        require(!t.contains(base),full+": physical and normalized forms are mutually exclusive");
        const auto f=unit_factor(units,*s,full);
        if(auto a=node.as_array()) {toml::array converted;for(const auto &v:*a)converted.push_back(numeric(v,full)/f);additions.insert(base,std::move(converted));}
        else additions.insert(base,numeric(node,full)/f);
        erase.push_back(name);
      }
    }
  }
  for(const auto &key:erase)t.erase(key);
  for(auto &[k,v]:additions)t.insert(k,v);
}
std::string resolve_path(const std::string &case_path,const std::string &p) {
  return (std::filesystem::path(case_path).parent_path()/p).lexically_normal().string();
}
void set_option(CaseConfig &c,const std::string &opt,const std::string &value,const std::string &key) {
  auto it=c.options.find(opt);
  require(it==c.options.end(),key+": conflicts with "+(c.data->applied_keys.count(opt)?c.data->applied_keys.at(opt):opt));
  c.options[opt]=value;c.sources[opt]="case:"+key;c.data->applied_keys[opt]=key;
}
std::string shell_quote(const std::string &s) {std::string r="'";for(char c:s)r+=c=='\''?"'\\''":std::string(1,c);return r+"'";}
std::vector<std::string> tokens(const std::string &s) {
  std::vector<std::string> out;std::string word;char quote=0;bool active=false;
  for(char c:s) {if(quote) {if(c==quote)quote=0;else word+=c;active=true;}
    else if(c=='\''||c=='"'){quote=c;active=true;}
    else if(std::isspace(static_cast<unsigned char>(c))) {if(active){out.push_back(word);word.clear();active=false;}}
    else {word+=c;active=true;}}
  require(!quote,"Unterminated option quote");if(active)out.push_back(word);return out;
}
bool option_token(const std::string &s) {return s.size()>1&&s[0]=='-'&&(std::isalpha(static_cast<unsigned char>(s[1]))||s[1]=='_');}
// The options of volume tags 3, 4, ... A part that sets only some of the material keys takes the others
// from the common value: that of [fields], or of the command line where it replaces [fields].
std::map<std::string,std::string> material_lists(const std::vector<std::array<double,3>> &materials,const std::map<std::string,std::string> &options) {
  std::map<std::string,std::string> lists;
  for(int k=0;k<3;++k) {
    const std::string key=material_keys[k],common=k==0?"-epsilon":"-"+key;
    if(materials.empty()||(k>0&&std::none_of(materials.begin(),materials.end(),[&](const auto &m){return is_finite(m[k]);})))continue;
    double fallback=k==0?4:0;
    if(const auto given=options.find(common);given!=options.end()&&!given->second.empty()) {
      std::istringstream text(given->second);require(bool(text>>fallback)&&(text>>std::ws).eof(),common+" needs a number, not "+given->second);
    }
    std::ostringstream list;list<<std::setprecision(17);
    for(const auto &m:materials)list<<(list.tellp()>0?",":"")<<(is_finite(m[k])?m[k]:fallback);
    lists[k==0?"-material_epsilon":"-material_"+key]=list.str();
  }
  return lists;
}
std::map<std::string,std::string> database(PetscOptions db=nullptr) {
  char *all=nullptr;PS_PETSC(PetscOptionsGetAll(db,&all));
  auto words=tokens(all?all:"");PS_PETSC(PetscFree(all));
  std::map<std::string,std::string> result;
  for(std::size_t i=0;i<words.size();++i) {
    require(option_token(words[i]),"Invalid PETSc option serialization");
    const auto k=lower_case(words[i]);result[k]=(i+1<words.size()&&!option_token(words[i+1]))?words[++i]:"";
  }
  return result;
}
}
CaseConfig CaseConfig::read(const std::string &filename) {
  CaseConfig c;c.path=std::filesystem::absolute(filename).lexically_normal().string();
  c.input_text=read_file(c.path);c.case_sha256=sha256(c.input_text);c.data=std::make_shared<Data>();
  c.data->input=toml::parse(c.input_text,c.path);
  auto &root=c.data->input;
  if(root.contains("normalization")) {
    auto n=root["normalization"].as_table();require(n,"normalization: expected table");
    for(const auto &[k,v]:*n)require(k=="number_density_cm3"||k=="number_density_m3"||k=="temperature_ev","Unknown normalization key: "+std::string(k.str()));
    require(n->contains("number_density_cm3")!=n->contains("number_density_m3"),"normalization: supply exactly one number_density_cm3 or number_density_m3");
    auto density=n->contains("number_density_cm3")?numeric(*n->get("number_density_cm3"),"normalization.number_density_cm3")*1e6:numeric(*n->get("number_density_m3"),"normalization.number_density_m3");
    require(n->contains("temperature_ev"),"normalization.temperature_ev is required");
    c.units=CaseUnits(density,numeric(*n->get("temperature_ev"),"normalization.temperature_ev"));
  }
  for(const auto *key:{"domain","mesh"}) {
    if(root.contains(key)) {require(root[key].is_table(),std::string(key)+": expected table");c.data->scene.insert(key,*root[key].as_table());convert_geometry(*c.data->scene[key].as_table(),key,c.units);}
    else c.data->scene.insert(key,toml::table{});
  }
  validate_case_geometry(c);
  // Materials are surface-law templates; explicit surface values override templates.
  toml::table expanded=root;
  if(auto materials=root["materials"].as_table()) {
    std::map<std::string,const toml::node*> leaves;flatten(*materials,"materials",leaves);
    for(auto &[k,v]:leaves) {
      auto parts=split(k);require(parts.size()>2,"materials: expected named surface law tables");
      parts[0]="surfaces";std::string test;for(auto &part:parts)test+=(test.empty()?"":".")+part;
      bool p=false;std::string i;auto spec=key_spec(test,p,i);require(spec&&*spec->option,"Unknown material key: "+k);
      if(std::string(spec->unit)!="tags"&&std::string(spec->unit)!="species")petsc_value(*v,*spec,p?unit_factor(c.units,*spec,k):1,k);
    }
    if(auto parts=c.data->scene["mesh"]["parts"].as_array())for(auto &part:*parts) {
      if(auto material=(*part.as_table())["material"].value<std::string>()) {
        auto law=(*materials)[*material].as_table();require(law,"Unknown material: "+*material);
        const auto name=(*part.as_table())["name"].value_or(std::string{});
        if(!expanded.contains("surfaces"))expanded.insert("surfaces",toml::table{});
        auto &surfaces=*expanded["surfaces"].as_table();
        if(!surfaces.contains(name))surfaces.insert(name,*law);
        else { // recursive merge, allowing a local emission subtable to override just one key
          const auto merge=[](auto &&self,toml::table &dest,const toml::table &defaults)->void {
            for(const auto &[k,v]:defaults) {if(!dest.contains(k))dest.insert(k,v);else if(v.is_table()&&dest[k].is_table())self(self,*dest[k].as_table(),*v.as_table());}
          };merge(merge,*surfaces[name].as_table(),*law);
        }
      }
    }
  } else require(!root.contains("materials"),"materials: expected table");
  std::map<std::string,int> species;
  if(auto array=root["particles"]["species"].as_array()) {
    require(!array->empty(),"particles.species must not be empty");
    set_option(c,"-nspecies",std::to_string(array->size()),"particles.species");
    for(std::size_t i=0;i<array->size();++i) {
      require((*array)[i].is_table(),"particles.species: expected array of tables");
      auto name=(*(*array)[i].as_table())["name"].value_or(i==0?std::string("electron"):i==1?std::string("ion"):"species"+std::to_string(i));
      require(species.emplace(name,i).second,"Duplicate species name: "+name);
    }
  }
  if(const auto settings=export_json(root);!settings.empty())check_export_settings(settings);
  expanded.erase("export");
  std::map<std::string,const toml::node*> leaves;flatten(expanded,"",leaves);
  std::set<int> configured_surfaces;
  std::map<std::string,const toml::node*> special;
  for(const auto &[key,node]:leaves) {
    if(key.rfind("mesh.",0)==0||key.rfind("domain.",0)==0||key=="mesh"||key=="domain") {
      bool physical=false;std::string idx;auto spec=key_spec(key,physical,idx);
      if(!spec||!*spec->option)continue; // geometry keys already checked above
    }
    if(key=="normalization"||key.rfind("normalization.",0)==0||key=="materials"||key.rfind("materials.",0)==0)continue;
    if(key.rfind("solver.petsc.",0)==0) {
      auto name=key.substr(13);require(std::regex_match(name,std::regex("[A-Za-z_][A-Za-z0-9_]*")),key+": expected PETSc option name without dash");
      require(name!="case"&&name!="options_file",key+": use the invocation to select case/options files");
      OptionSpec spec={"","real","","none","","","","",""};
      if(node->is_string())spec.type="string";else if(node->is_boolean())spec.type="bool";
      require(node->is_string()||node->is_boolean()||node->is_number(),key+": PETSc value must be string, number or bool");
      set_option(c,"-"+name,petsc_value(*node,spec,1,key),key);continue;
    }
    bool physical=false;std::string index;auto spec=key_spec(key,physical,index);
    if(node->is_table()&&node->as_table()->empty()) {
      bool known=false;
      for(const auto &s:option_registry()) {
        auto prefix=std::string(s.key);std::string idx;
        while(!prefix.empty()) {if(match(prefix,key,idx)){known=true;break;}const auto pos=prefix.rfind('.');if(pos==std::string::npos)break;prefix.resize(pos);}
      }
      require(known,"Unknown case table: "+key);continue;
    }
    require(spec,"Unknown case key: "+key);
    if(!*spec->option) {special[key]=node;continue;}
    auto opt=substitute(spec->option,"<i>",index);
    if(opt.find("<tag>")!=std::string::npos) {
      auto tag=c.surfaces.find(index);require(tag!=c.surfaces.end(),key+": unknown mesh surface "+index);
      opt=substitute(opt,"<tag>",std::to_string(tag->second));
      if(opt.rfind("-surface_",0)==0)configured_surfaces.insert(tag->second);
    }
    std::string value;
    if(std::string(spec->unit)=="tags") {
      require(node->is_array(),key+": expected surface names array");
      std::set<int> listed; // several names can share a tag
      for(const auto &item:*node->as_array()) {const auto name=string_value(item,key);require(c.surfaces.count(name),key+": unknown mesh surface "+name);const int tag=c.surfaces.at(name);if(!listed.insert(tag).second)continue;if(!value.empty())value+=",";value+=std::to_string(tag);}
      require(!value.empty(),key+": surface list must not be empty");
    } else if(std::string(spec->unit)=="species") {
      auto name=string_value(*node,key);require(species.count(name),key+": unknown species "+name);value=std::to_string(species.at(name));
    } else value=petsc_value(*node,*spec,physical?unit_factor(c.units,*spec,key):1,key);
    if(opt=="-mesh"||opt=="-mesh_state"||opt=="-restart")value=resolve_path(c.path,value);
    // Several insulators share the existing material interface tag 30. Equal
    // laws can be repeated by name; contradictory laws are rejected explicitly.
    if(c.options.count(opt)&&!index.empty()&&opt.rfind("-surface_",0)==0&&split(c.data->applied_keys[opt])[1]!=index) {
      require(c.options.at(opt)==value,key+": conflicting laws on shared dielectric interface tag");
    } else set_option(c,opt,value,key);
  }
  for(const auto &[opt,value]:material_lists(c.data->materials,c.options))set_option(c,opt,value,"mesh.parts.<i>."+(opt=="-material_epsilon"?"epsilon_r":opt.substr(std::string("-material_").size())));
  for(const auto &[opt,value]:std::map<std::string,std::string>(c.options))
    if(value=="outer_sheath"&&opt.rfind("-reservoir_",0)==0) {
      // The outer solutions are in SI units.
      require(c.units.density_m3>0,"mode = \"outer_sheath\" requires [normalization]");
      set_option(c,"-sheath_reference_density_m3",number(c.units.density_m3),"normalization (outer sheath units)");
      set_option(c,"-sheath_reference_temperature_ev",number(c.units.temperature_ev),"normalization (outer sheath units)");
    }
  if(!configured_surfaces.empty()&&!c.options.count("-surface_tags")) {
    std::string value="10,11,20,30,50";for(int tag:configured_surfaces)if(tag!=10&&tag!=11&&tag!=20&&tag!=30&&tag!=50)value+=","+std::to_string(tag);
    set_option(c,"-surface_tags",value,"surfaces (derived tags)");
  }
  if(auto axes=root["domain"]["periodic_axes"].as_array()) {
    std::array<int,3> periodic{};for(auto &axis:*axes){auto v=string_value(axis,"domain.periodic_axes");require(v=="x"||v=="y"||v=="z","periodic_axes: expected x/y/z");const auto i=std::string("xyz").find(v);require(!periodic[i],"Repeated periodic axis");periodic[i]=1;}
    set_option(c,"-periodic",std::to_string(periodic[0])+","+std::to_string(periodic[1])+","+std::to_string(periodic[2]),"domain.periodic_axes");
  }
  if(auto parts=c.data->scene["mesh"]["parts"].as_array())for(auto &p:*parts)if((*p.as_table())["kind"]=="slab") {
    for(const auto *key:{"n","grading","dielectric","surface_amplitude"})if(auto node=p.as_table()->get(key)) {
      const auto opt="-"+std::string(key);const auto spec=find_option(opt);set_option(c,opt,petsc_value(*node,*spec,1,key),"mesh.parts.slab."+std::string(key));
    }
  }
  for(auto &[key,node]:special)if(key.find(".sampling.particles_per_reference_volume")!=std::string::npos) {
    const auto base=key.substr(0,key.rfind('.'));const auto i=split(key)[2];
    auto volume=1.;const auto normal=base+".reference_volume",phys=normal+"_m3";
    require(!(special.count(normal)&&special.count(phys)),base+": reference_volume forms are mutually exclusive");
    if(special.count(normal))volume=numeric(*special.at(normal),normal);
    if(special.count(phys))volume=numeric(*special.at(phys),phys)/c.units.factor("volume");
    const auto count=numeric(*node,key);require(count>0&&volume>0,key+": count and volume must be positive");
    set_option(c,"-species_"+i+"_weight",number(volume/count),key+" (derived weight)");
  }
  for(auto &[key,node]:special)if(key.find(".sampling.reference_volume")!=std::string::npos)require(special.count(key.substr(0,key.rfind('.'))+".particles_per_reference_volume"),key+": requires particles_per_reference_volume");
  const double dt=c.options.count("-dt")?std::stod(c.options.at("-dt")):.005;
  require(dt>0,"run.dt must be positive");
  for(const auto &[base,opt]:std::map<std::string,std::string>{{"run.end_time","-steps"},{"output.interval","-output_every"},{"output.checkpoint_interval","-checkpoint_every"},{"output.ema.interval","-ema_every"}}) {
    require(!(special.count(base)&&special.count(base+"_s")),base+": physical and normalized forms are mutually exclusive");
    const auto key=special.count(base)?base:base+"_s";if(!special.count(key))continue;
    require(!c.options.count("-restart"),key+": a restart takes dt from the state; count in steps instead (run.steps, output.every, output.checkpoint_every, output.ema.every)");
    const auto t=numeric(*special.at(key),key)/(key==base?1:c.units.factor("time"));const auto steps=t/dt;
    require(steps>=0&&steps<=std::numeric_limits<int>::max()&&std::abs(steps-std::round(steps))<=1e-10*std::max(1.,steps),key+": must be a nonnegative integer multiple of dt");
    set_option(c,opt,std::to_string(static_cast<int>(std::round(steps))),key);
  }
  if(c.options.count("-periodic")&&!c.data->scene["domain"].as_table()->contains("periodic_axes")) {
    toml::array axes;auto values=split(c.options.at("-periodic"),',');
    require(values.size()==3,"periodic needs three flags");
    for(int i=0;i<3;++i)if(values[i]=="1")axes.push_back(std::string(1,"xyz"[i]));
    c.data->scene["domain"].as_table()->insert("periodic_axes",axes);
  }
  const toml::table written=*c.data->scene["mesh"].as_table();
  automatic_sizes(c);
  // Under automatic selection a scene the builtin mesher rejects up front
  // (overlapping bounds, background above max_tets, ...) goes to gmsh instead
  // of stopping. An explicit mode or part generator keeps the error.
  if(c.mesh_mode=="builtin"&&c.generator_reason!="explicit mesh.mode") {
    bool forced=false;
    if(auto parts=c.data->scene["mesh"]["parts"].as_array())for(auto &p:*parts)forced=forced||(*p.as_table())["generator"].value_or(std::string{})=="builtin";
    if(case_builtin_rounded_features(c.data->scene)) {
      if(forced)c.generator_reason+="; explicit builtin: rotated box/cylinder edges are rounded";
      else {c.mesh_mode="gmsh";c.generator_reason="rotated box/cylinder requires gmsh to preserve sharp edges";}
    }
    if(!forced&&c.mesh_mode=="builtin")try{case_builtin_auto_scope(c.data->scene);case_builtin(c.data->scene,true,true);}catch(const std::exception &e){c.mesh_mode="gmsh";c.generator_reason=std::string("builtin rejected the scene (")+e.what()+"); auto fell back to gmsh";}
    if(c.mesh_mode=="gmsh"){c.data->scene.insert_or_assign("mesh",written);c.data->sizing.clear();automatic_sizes(c);} // the sizes for this generator
  }
  auto mesh=*c.data->scene["mesh"].as_table();mesh.erase("sizing");mesh.erase("refine");mesh.erase("field_error");mesh.erase("cache");mesh.erase("file");mesh.erase("write");mesh.erase("only");
  // The mesh depends on the volume tags, not on the materials behind them.
  if(auto parts=mesh["parts"].as_array())for(auto &p:*parts)for(const auto *key:material_keys)p.as_table()->erase(key);
  // Canonical normalized scene includes normalization and OBJ content; changing
  // a referenced surface or the physical length scale invalidates its cache.
  std::string external;
  if(auto parts=mesh["parts"].as_array())for(auto &p:*parts)if(auto file=(*p.as_table())["path"].value<std::string>())external+=file_sha256(resolve_path(c.path,*file));
  if(c.mesh_mode=="kuhn"||c.mesh_mode=="builtin")c.make_mesh(true);
  // The Gmsh generator also reads the target of the error, the limits of the sizes and the Debye length.
  if(c.mesh_mode=="gmsh"&&c.data->sizing.contains("field_error"))external+=canonical(c.data->sizing);
  c.cache_key=sha256((c.mesh_mode=="builtin"?"talus-builtin-v4\n":c.mesh_mode=="gmsh"?"talus-mesh-v4\n":"talus-mesh-v1\n")+canonical(*c.data->scene["domain"].node())+canonical(mesh)+external);
  return c;
}
bool CaseConfig::generates_mesh()const {return data&&(mesh_mode=="kuhn"||mesh_mode=="builtin")&&!options.count("-mesh")&&!options.count("-mesh_state");}
RawMesh CaseConfig::make_mesh(bool validate_only)const {
  if(mesh_mode=="builtin")return case_builtin(data->scene,validate_only);
  if(!data->scene["mesh"]["grid_in_metres"].value_or(false))return case_kuhn(data->scene,validate_only);
  require(units.density_m3>0,"grid_in_metres requires normalization and physical length keys");
  require(data->sizing.empty(),"grid_in_metres requires mesh.sizing = \"manual\" with dx_m or surface_size_m; the automatic sizes are normalized");
  const auto check_lengths=[&](auto &&self,const toml::table &table,const std::string &path)->void {
    for(const auto &[key,node]:table) {
      const auto full=path+"."+std::string(key.str());
      if(auto sub=node.as_table())self(self,*sub,full);
      else if(auto a=node.as_array();a&&!a->empty()&&a->front().is_table()) {
        for(std::size_t i=0;i<a->size();++i)self(self,*(*a)[i].as_table(),full+"."+std::to_string(i));
      }else {bool physical=false;std::string index;auto spec=key_spec(full,physical,index);
        require(!spec||std::string(spec->unit)!="length"||physical,"grid_in_metres requires _m length keys: "+full);}
    }
  };
  for(auto key:{"domain","mesh"})if(auto table=data->input[key].as_table())check_lengths(check_lengths,*table,key);
  const auto scale=units.factor("length");auto scene=data->scene;
  // Use original metre literals, avoiding a divide/multiply round trip. This
  // preserves the historical C3 arange/graded operation order exactly.
  const auto restore=[&](auto &&self,toml::table &dst,const toml::table &src)->void {
    for(const auto &[k,v]:src) {
      std::string name(k.str());
      if(v.is_table())self(self,*dst[name].as_table(),*v.as_table());
      else if(v.is_array()&&!v.as_array()->empty()&&v.as_array()->front().is_table()) {
        for(std::size_t i=0;i<v.as_array()->size();++i)self(self,*(*dst[name].as_array())[i].as_table(),*(*v.as_array())[i].as_table());
      }else if(name.size()>2&&name.substr(name.size()-2)=="_m")dst.insert_or_assign(name.substr(0,name.size()-2),v);
    }
  };
  for(auto key:{"domain","mesh"})if(auto table=data->input[key].as_table())restore(restore,*scene[key].as_table(),*table);
  auto raw=case_kuhn(scene,validate_only);for(auto &p:raw.points)for(auto &x:p)x/=scale;return raw;
}
void CaseConfig::require_unit_box(const std::map<std::string,std::string> &options)const {
  if(!data||mesh_mode!="slab"||options.count("-mesh")||options.count("-mesh_state")||options.count("-restart"))return;
  const auto &domain=*data->scene["domain"].as_table(),&mesh=*data->scene["mesh"].as_table();
  for(const auto &[key,corner]:std::map<std::string,double>{{"box_min",0},{"box_max",1}})if(auto a=domain[key].as_array())
    for(const auto &x:*a)require(x.value_or(corner)==corner,"domain."+key+": without parts, or with a slab part, the mesh is the unit cube; add a ground or an object");
  const auto free=options.find("-free_space");const bool open=free!=options.end()&&std::set<std::string>{"","1","true","yes","on"}.count(lower_case(free->second));
  require(open||domain["boundary"].value_or(std::string("electrodes"))=="electrodes","domain.boundary: the slab has electrodes and side walls; it is open only with fields.free_space");
  if(auto models=mesh["boundary_models"].as_table())for(const auto &[side,model]:*models) {
    const std::string own=open?"open":side.str()=="sides"?"wall":"fixed";
    require(model.value_or(own)==own,"mesh.boundary_models."+std::string(side.str())+": this side of the slab is "+own+"; add a ground or an object to choose");
  }
}
void CaseConfig::require_external_fields(const std::map<std::string,std::string> &options)const {
  if(!data)return;
  const auto inputs=data->input["export"]["inputs"].as_array();if(!inputs)return;
  const auto floating=options.find("-floating_tags");
  const bool sheath=std::any_of(options.begin(),options.end(),[](const auto &o){return o.first.rfind("-reservoir_",0)==0&&o.second=="outer_sheath";});
  for(const auto &input:*inputs) {
    auto to=toml::node_view<const toml::node>(input)["to"].value_or(std::string());
    if(to.rfind("talus.",0)==0)to.erase(0,6);
    const auto selection=toml::node_view<const toml::node>(input)["selection"].as_table();
    require(to!="potential"||!selection||selection->empty(),whole_potential);
    if(selection&&(to=="e0"||to=="b0"))for(const auto &[axis,part]:*selection) {
      const auto component=[&](const toml::node &n){const auto i=n.value<std::int64_t>();require(!i||(*i>=-3&&*i<=2),"[export] "+to+": the components are 0 (x), 1 (y) and 2 (z), not "+std::to_string(*i));};
      if(const auto ends=part.as_array())for(const auto &n:*ends)component(n);else component(part);
    }
    require(to!="e0"||floating==options.end()||floating->second.empty(),"[export] e0: floating conductors cannot respond to a uniform external field; give its potential instead (to = \"potential\")");
    require((to!="e0"&&to!="potential")||!sheath,"[export] "+to+": the outer sheath knows no external electric field");
  }
}
void CaseConfig::select_mesh(bool external_override) {
  if(external_override||options.count("-mesh")||options.count("-mesh_state")||mesh_mode!="gmsh")return;
  const auto dir=data->scene["mesh"]["cache"].value_or(std::string(".talus-mesh-cache"));
  const auto file=resolve_path(path,dir+"/"+cache_key+".msh");
  require(std::filesystem::is_regular_file(file),"Missing mesh cache: "+file+"\nBuild it before the MPI job:\ntalusx mesh "+shell_quote(path));
  options["-mesh"]=file;sources["-mesh"]="case:mesh cache";
}
// The scene without the key that automatic_sizes hands to the builtin mesher; [mesh_sizing] shows the size.
static toml::table public_scene(toml::table scene) {
  if(auto parts=scene["mesh"]["parts"].as_array())for(auto &p:*parts)p.as_table()->erase("edge_size");
  return scene;
}
std::string CaseConfig::json()const {
  toml::table result;
  toml::table opts,sources_table,surface_table,scales;
  for(auto &[k,v]:options)opts.insert(k,v);
  for(auto &[k,v]:sources)sources_table.insert(k,v);
  for(auto &[k,v]:surfaces)surface_table.insert(k,v);
  for(auto &[k,v]:units.scales)scales.insert(k,v);
  result.insert("options",opts);result.insert("sources",sources_table);result.insert("surfaces",surface_table);result.insert("scales",scales);
  result.insert("scene",public_scene(data->scene));result.insert("case_sha256",case_sha256);result.insert("cache_key",cache_key);result.insert("mesh_mode",mesh_mode);
  result.insert("generator_used",mesh_mode);result.insert("generator_reason",generator_reason);
  if(!data->sizing.empty())result.insert("mesh_sizing",data->sizing);
  std::ostringstream out;out<<toml::json_formatter(result);return out.str();
}
std::string CaseArguments::file(int argc,char **argv,int i) {
  const std::string arg=argv[i];
  if(arg=="-case")return i+1<argc?argv[i+1]:"";
  return i==1&&arg.size()>5&&arg.substr(arg.size()-5)==".toml"?arg:"";
}
CaseArguments::CaseArguments(int argc,char **argv) {
  arguments.emplace_back(argv[0]);
  for(int i=1;i<argc;++i) {
    const std::string arg=argv[i];
    const bool named=arg=="-case";require(!named||(i+1<argc&&*argv[i+1]),"-case requires filename");
    if(const auto name=file(argc,argv,i);named||!name.empty()) {
      require(!active,"Specify only one case TOML");active=true;
      config=CaseConfig::read(name);
      if(named)++i;
    } else arguments.push_back(arg=="-o"||arg=="--output"?"-output":arg=="--version"?"-version":arg);
  }
  for(auto &a:arguments)pointers.push_back(a.data());pointers.push_back(nullptr);
}
void CaseArguments::apply() {
  // PETSc remains responsible for parsing options files (quoting and includes).
  // Reapply file layers followed by argv so CLI wins regardless of argument order.
  auto base=database();std::map<std::string,std::string> final=config.options;origins=config.sources;
  for(auto &[k,v]:base)if(!final.count(k)){final[k]=v;origins[k]="PETSc initialization";}
  std::vector<std::string> cli{arguments[0]};
  for(std::size_t i=1;i<arguments.size();++i) {
    if(arguments[i]=="-options_file") {
      require(i+1<arguments.size(),"-options_file requires filename");auto file=arguments[++i];PetscOptions db;
      PS_PETSC(PetscOptionsCreate(&db));PS_PETSC(PetscOptionsInsertFile(PETSC_COMM_WORLD,db,file.c_str(),PETSC_TRUE));
      for(auto &[k,v]:database(db)){final[k]=v;origins[k]="options_file:"+file;}
      PS_PETSC(PetscOptionsDestroy(&db));
    }else cli.push_back(arguments[i]);
  }
  PetscOptions db;PS_PETSC(PetscOptionsCreate(&db));std::vector<char*> ptr;
  for(auto &s:cli)ptr.push_back(s.data());ptr.push_back(nullptr);int argc=cli.size();char **argv=ptr.data();
  PS_PETSC(PetscOptionsInsertArgs(db,argc,argv));
  for(auto &[k,v]:database(db)){final[k]=v;origins[k]="command line";}
  PS_PETSC(PetscOptionsDestroy(&db));
  if(!active) {
    for(auto &[k,v]:base)if(!final.count(k)||final[k]!=v)origins[k]="PETSc initialization";
    return; // Keep legacy database values and used flags exactly as PETSc initialized them.
  }
  if(config.data)for(auto &[opt,value]:material_lists(config.data->materials,final))
    if(origins[opt].rfind("case:",0)==0)final[opt]=value;
  if(!final.count("-restart")) {
    // A conductor part is a floating body; without the declaration the mesh
    // loader only reports an undeclared exterior tag number.
    std::set<std::string> floating;
    if(final.count("-floating_tags"))for(auto &v:split(final.at("-floating_tags"),','))floating.insert(v);
    for(auto &[name,tag]:config.surfaces)
      require(tag<100||floating.count(std::to_string(tag)),"conductor part '"+name+"' (tag "+std::to_string(tag)+") must be listed in fields.floating_surfaces");
  }
  const bool external=final.count("-mesh")||final.count("-mesh_state")||final.count("-restart");
  config.require_unit_box(final);
  config.require_external_fields(final);
  config.select_mesh(external||final.count("-check_case"));
  if(config.options.count("-mesh")&&!final.count("-mesh")){final["-mesh"]=config.options.at("-mesh");origins["-mesh"]=config.sources.at("-mesh");}
  for(auto &[k,v]:final)PS_PETSC(PetscOptionsSetValue(nullptr,k.c_str(),v.empty()?nullptr:v.c_str()));
  config.options=final;config.sources=origins;
}
void CaseConfig::write_resolved(const std::string &output,const std::map<std::string,std::string> &final,const std::map<std::string,std::string> &origins)const {
  toml::table result;
  const auto supplied=[&](const char *key){auto it=final.find(key);return it!=final.end()&&!it->second.empty();};
  const bool external=supplied("-mesh_state")||supplied("-restart")||(supplied("-mesh")&&(!origins.count("-mesh")||origins.at("-mesh")!="case:mesh cache"));
  result.insert("case_sha256",case_sha256);result.insert("mesh_sha256",mesh_sha256);result.insert("mesh_cache_key",cache_key);result.insert("generator_version",!external&&mesh_mode=="builtin"?"talus-builtin-v4":!external&&mesh_mode=="gmsh"?"talus-mesh-v4":"talus-mesh-v1");
  result.insert("mesh_hash_kind",mesh_hash_kind);
  result.insert("generator_used",external?"external":mesh_mode);result.insert("generator_reason",external?"mesh/restart input overrides case generation":generator_reason);
  result.insert("input",data?data->input:toml::table{});
  if(data) {
    const auto scene=public_scene(data->scene);
    result.insert("geometry_normalized",scene);
    if(!external&&!data->sizing.empty())result.insert("mesh_sizing",data->sizing);
    if(units.density_m3>0) {
      auto physical_scene=scene;
      const auto physicalize=[&](auto &&self,toml::table &table,const std::string &path)->void {
        toml::table converted;std::vector<std::string> remove;
        for(auto &[key,node]:table) {
          const auto full=path+"."+std::string(key.str());
          if(auto sub=node.as_table())self(self,*sub,full);
          else if(auto a=node.as_array();a&&!a->empty()&&a->front().is_table()) {
            for(std::size_t i=0;i<a->size();++i)self(self,*(*a)[i].as_table(),full+"."+std::to_string(i));
          }else {
            bool physical=false;std::string index;auto spec=key_spec(full,physical,index);
            if(spec&&std::string(spec->unit)=="length") {
              const auto k=std::string(key.str())+"_m";remove.emplace_back(key.str());
              if(auto a=node.as_array()){toml::array values;for(auto &v:*a)values.push_back(numeric(v,full)*units.factor("length"));converted.insert(k,values);}
              else converted.insert(k,numeric(node,full)*units.factor("length"));
            }
          }
        }
        for(auto &key:remove)table.erase(key);for(auto &[k,v]:converted)table.insert(k,v);
      };
      for(auto key:{"domain","mesh"})physicalize(physicalize,*physical_scene[key].as_table(),key);
      result.insert("geometry_physical",physical_scene);
    }
  }
  toml::table normalization,scales,values,surface_table;
  if(units.density_m3>0){normalization.insert("number_density_m3",units.density_m3);normalization.insert("temperature_ev",units.temperature_ev);}
  for(auto &[k,v]:units.scales)scales.insert(k,v);
  result.insert("normalization",normalization);result.insert("scales",scales);
  for(auto &[key,value]:final) {
    toml::table row;row.insert("normalized",value);row.insert("source",origins.count(key)?origins.at(key):"builtin default");
    if(auto spec=find_option(key)) {
      row.insert("key",spec->key);row.insert("unit",spec->unit);
      const std::string type=spec->type;
      if(units.scales.count(spec->unit)&&(type=="real"||type=="vector"||type=="reals")) {
        try {toml::array physical;for(auto &v:split(value,','))physical.push_back(std::stod(v)*units.factor(spec->unit));row.insert("physical",physical);}catch(const std::exception &){}
      }
    }
    values.insert(key,row);
  }
  for(auto &[k,v]:surfaces)surface_table.insert(k,v);
  result.insert("values",values);result.insert("surfaces",surface_table);
  std::filesystem::create_directories(output);
  std::ofstream out(output+"/case.resolved.toml");out<<toml::toml_formatter(result)<<'\n';out.close();require(bool(out),"Cannot write case.resolved.toml");
  if(!input_text.empty()){std::ofstream copy(output+"/case.input.toml");copy<<input_text;copy.close();require(bool(copy),"Cannot copy case input");}
}
void CaseArguments::write_resolved(const std::string &output,const std::string &mesh)const {
  auto copy=config;
  if(!mesh.empty()){copy.mesh_sha256=file_sha256(mesh);copy.mesh_hash_kind="file-sha256";}
  auto values=database();for(auto &[k,v]:observed_options())values[k]=v;
  copy.write_resolved(output,values,origins);
}
} // namespace ps
