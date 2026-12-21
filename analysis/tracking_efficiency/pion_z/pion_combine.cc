#include "../pair_diagnostics.h"
#include <array>
#include <iomanip>
namespace pion{
using namespace lftrack;
using V=std::array<double,4>;
using Key=std::tuple<string,string,string,string>;
using Map=std::map<Key,V>;
void add(V&v,double a,double m,double w=1.){
 v[0]+=w*a;v[1]+=w*m;v[2]+=w*w*a;v[3]+=w*w*m;
}
void eq(const V&a,const V&b){
 for(int i=0;i<4;++i)require(std::abs(a[i]-b[i])<=1.e-9*std::max(1.,b[i]),"disagreement with the official marginals");
}
V read(const lfmc::Row&r){return {stod(r.at("A")),stod(r.at("M")),stod(r.at("sumw2_A")),stod(r.at("sumw2_M"))};}
void combine(const fs::path &snap){
 const auto d=snap/"tracking_efficiency",q=d/"pion_z",tr=d/"diagnostics";
 const auto w=read_weights(snap/"tables/weights.csv");
 Map counts;
 for(const auto&s:w){
  const auto rows=lfmc::read_csv((q/(s.name+".csv")).string());
  require(rows.size()==60,"Incomplete pion/vertex table");
  for(const auto&r:rows){
   const auto& sample=r.at("sample"),h=r.at("species"),p=r.at("pion"),z=r.at("abs_z");
   require(sample==s.name,"wrong sample");
   const auto a=stod(r.at("A")),m=stod(r.at("M"));require(a>=m && m>=0,"invalid counts");
   require(!counts.count({sample,h,p,z}),"duplicate cell");
   add(counts[{sample,h,p,z}],a,m);
   if(s.nominal){add(counts[{"raw",h,p,z}],a,m);add(counts[{"weighted",h,p,z}],a,m,s.w);}
  }
 }
 require(counts.size()==420,"missing cells");
 const auto relevant=[](auto&r){return r.at("bin")=="0"&&r.at("region")=="JC"&&r.at("jet")=="pt5_inf";};
 int np=0,nz=0,nt=0;
 for(const auto&r:lfmc::read_csv((tr/"kinematics.csv").string()))if(relevant(r)&&r.at("profile")=="second_pt"){
  const auto x=stod(r.at("lo"));string p=x<.1?"lt0.1":x<.15?"0.1to0.15":x<.2?"0.15to0.2":"ge0.2";
  const auto &v=counts.at({r.at("sample"),r.at("species"),p,"all"});
  V u{stod(r.at("A")),stod(r.at("M")),0,0};eq({v[0],v[1],0,0},u);++np;
 }
 Map zsum;
 for(const auto&r:lfmc::read_csv((tr/"event_vertex/vertex_summary.csv").string()))if(relevant(r)&&r.at("axis")=="abs_z10"){
  int lo=stoi(r.at("group"));
  auto &v=zsum[{r.at("sample"),r.at("species"),"all",lo<10?"lt10":lo<20?"10to20":"ge20"}];
  auto d=read(r);for(int i=0;i<4;++i)v[i]+=d[i];
 }
 for(auto &[key,value]:zsum){eq(counts.at(key),value);++nz;}
 for(const auto&r:lfmc::read_csv((tr/"pair_summary.csv").string()))if(relevant(r)){
  eq(counts.at({r.at("sample"),r.at("species"),"all","all"}),read(r));++nt;
 }
 require(np==84&&nz==63&&nt==21,"missing verification rows");
 std::ofstream out(q/"pion_vertex.csv.tmp");out.exceptions(std::ios::badbit|std::ios::failbit);
 out<<std::setprecision(17)<<"sample,species,pion,abs_z,A,M,efficiency,sumw2_A,sumw2_M\n";
 for(const auto &[key,v]:counts){
  const auto &[s,h,p,z]=key;
  if(z=="all"){
   V u{};
   for(const auto *a:{"lt10","10to20","ge20"}){auto &b=counts.at({s,h,p,a});for(int i=0;i<4;++i)u[i]+=b[i];}
   eq(u,v);
  }
  if(p=="all"){
   V u{};
   for(const auto *a:{"lt0.1","0.1to0.15","0.15to0.2","ge0.2"}){auto &b=counts.at({s,h,a,z});for(int i=0;i<4;++i)u[i]+=b[i];}
   eq(u,v);
  }
  out<<s<<','<<h<<','<<p<<','<<z<<','<<v[0]<<','<<v[1]<<','<<(v[0]>0?lfmc::number(v[1]/v[0]):"")<<','<<v[2]<<','<<v[3]<<'\n';
 }
 out.close();
 fs::rename(q/"pion_vertex.csv.tmp",q/"pion_vertex.csv");
 std::cout<<"PASS "<<np<<" pion, "<<nz<<" vertex and "<<nt<<" overall counts; "<<counts.size()<<" joint records.\n";
}
}
int main(int argc,char**argv)try{
 if(argc!=2)throw std::runtime_error("pion_combine SNAPSHOT");
 pion::combine(argv[1]);return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
