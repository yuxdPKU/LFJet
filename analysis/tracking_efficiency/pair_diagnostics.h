#pragma once
#include <mc/analysis.h>
#include <include/lfjet_csv.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <utility>

namespace lftrack
{
using std::string;
using std::vector;
namespace fs=std::filesystem;
inline void require(bool ok,const string &what)
{
  if (!ok) throw std::runtime_error(what);
}

// The first daughter is the (anti)proton for baryons, or pi+ for a K short.
// Links are associations, not a measurement of an individual track's purity.
enum State { Neither, First, Second, Shared, Weak, Pass, Missing, NStates };
constexpr int nominal=15;
constexpr std::array<int,7> thresholds{0,5,10,15,20,25,30};
struct Result
{
  State initial=Missing;
  double pt[2]{}, best[2]{-1,-1}, pair_score=-1, radius=0;
  State at(double w) const {return initial==Weak && pair_score>w ? Pass : initial;}
};

inline Result diagnose(const lfmc::Mother &m,const lfmc::Event &ev,double r)
{
  const int p=m.pdg==310?211:(m.pdg>0?2212:-2212);
  const int q=m.pdg<0?211:-211;
  const int a=m.d[0].pdg==p?0:1,b=1-a;
  require(m.d[a].pdg==p && m.d[b].pdg==q && m.d[a].id!=m.d[b].id,"Unexpected charged daughters");
  Result y;
  y.pt[0]=std::hypot(m.d[a].px,m.d[a].py);
  y.pt[1]=std::hypot(m.d[b].px,m.d[b].py);
  y.radius=r;
  const auto x=ev.links.find(m.d[a].id), z=ev.links.find(m.d[b].id);
  if (x==ev.links.end() || z==ev.links.end()) return y;
  const auto &u=x->second,&v=z->second;
  for(const auto &t:u) y.best[0]=std::max(y.best[0],double(t.weight));
  for(const auto &t:v) y.best[1]=std::max(y.best[1],double(t.weight));
  if (u.empty() || v.empty()) y.initial=u.empty()?(v.empty()?Neither:Second):First;
  else
  {
    // Existence of a distinct pair is tested over all combinations at each threshold.
    for (const auto &l:u) for(const auto &h:v)
      if (l.id!=h.id) y.pair_score=std::max(y.pair_score,double(std::min(l.weight,h.weight)));
    y.initial=y.pair_score<0?Shared:Weak;
  }
  return y;
}

struct Counts
{
  std::array<long long,NStates> n{};
  void fill(State s) {++n.at(s);}
  long long total() const {return std::accumulate(n.begin(),n.end(),0LL);}
};
const vector<double> ptEdges{0,.05,.10,.15,.20,.25,.30,.4,.5,.6,.8,1.,1.5,2.,3.,5.,1e9};
const vector<double> rEdges{0,1,2,3,4,5,6,8,10,12,15,20,25,30,40,60,1e9};
const vector<double> wEdges{0,1,6,11,16,21,26,31,36,41,46,51,56,61,1e9};
const vector<double> softEdges{0,.10,.15,.20,.25,.30,.4,.6,1e9};
const vector<double> coarseR{0,2,4,6,10,20,1e9};
inline size_t idx(const vector<double>& edges,double v)
{
  if (!(v>=edges.front() && v<edges.back())) throw std::runtime_error("Invalid truth variable");
  return size_t(std::upper_bound(edges.begin(),edges.end(),v)-edges.begin()-1);
}

struct Cell
{
  Counts total;
  std::array<Counts,thresholds.size()> cuts{};
  vector<Counts> first=vector<Counts>(ptEdges.size()-1),second=first,radii=vector<Counts>(rEdges.size()-1);
  vector<Counts> w1=vector<Counts>(wEdges.size()-1),w2=w1;
  vector<Counts> joint=vector<Counts>((softEdges.size()-1)*(coarseR.size()-1));
  void fill(const Result &y)
  {
    const State s=y.at(nominal);
    total.fill(s);
    for (size_t j=0;j<cuts.size();++j) cuts[j].fill(y.at(thresholds[j]));
    first[idx(ptEdges,y.pt[0])].fill(s);
    second[idx(ptEdges,y.pt[1])].fill(s);
    radii[idx(rEdges,y.radius)].fill(s);
    if (y.best[0]>=0) w1[idx(wEdges,y.best[0])].fill(s);
    if (y.best[1]>=0) w2[idx(wEdges,y.best[1])].fill(s);
    joint[idx(coarseR,y.radius)*(softEdges.size()-1)+idx(softEdges,y.pt[1])].fill(s);
  }
  void check() const
  {
    auto sum=[](const vector<Counts>& profile) {
      Counts c;
      for(const auto &r:profile)for(int i=0;i<NStates;i++)c.n[i]+=r.n[i];
      return c;
    };
    for(const auto *v:{&first,&second,&radii,&joint})
      require(sum(*v).n==total.n,"Nonconserving profile");
    require(sum(w1).total()==total.total()-total.n[Neither]-total.n[Second]-total.n[Missing],"First-link count mismatch");
    require(sum(w2).total()==total.total()-total.n[Neither]-total.n[First]-total.n[Missing],"Second-link count mismatch");
    long long last=total.total();
    for(size_t i=0;i<cuts.size();++i){
      require(cuts[i].total()==total.total() && cuts[i].n[Pass]<=last,"Threshold scan inconsistent");
      if(thresholds[i]==nominal)require(cuts[i].n==total.n,"Nominal mismatch");
      last=cuts[i].n[Pass];
    }
  }
};

const vector<string> speciesNames{"Kshort","Lambda","LambdaBar"};
const vector<string> regions{"JC","PC+","PC-","PC"};
const vector<string> jets{"pt5_10","pt10_inf","pt5_inf"};
using Group=std::pair<string,string>;
inline vector<Group> groups(){
  vector<Group> g{{"Inclusive","all"}};
  for(const auto &r:regions)for(const auto &j:jets)g.emplace_back(r,j);
  return g;
}
struct Study
{
  using Index=std::tuple<string,string,string>;
  std::map<Index,std::array<Cell,9>> counts;
  Study(){ for (const auto &h:speciesNames)for(const auto &[r,j]:groups())counts.try_emplace({h,r,j}); }
  void fill(const string &h,const lfmc::Bin &t,const Result &y)
  {
    auto add=[&](const string&r,const string&j,int bin){
      auto &cells=counts.at({h,r,j});
      cells.at(bin+1).fill(y);
      cells[0].fill(y);
    };
    add("Inclusive","all",t.pt);
    t.visit(add);
  }
  void save(const fs::path& dir,const string &sample) const;
};
const string fields="A,none,first_only,second_only,shared_only,weak,M,missing,sumw2_A,sumw2_M";
inline void write(std::ostream &out,const Counts &c)
{
  out<<','<<c.total();
  for (const auto v:c.n)out<<','<<v;
  out<<','<<c.total()<<','<<c.n[Pass]<<'\n';
}
inline void Study::save(const fs::path& dir,const string &sample)const
{
  std::ofstream o(dir/"diagnostics.csv"),u(dir/"pt_radius.csv");
  o.exceptions(std::ios::failbit|std::ios::badbit);
  u.exceptions(std::ios::failbit|std::ios::badbit);
  o<<"sample,species,region,jet,bin,axis,low,high,"<<fields<<'\n';
  u<<"sample,species,region,jet,bin,second_pt_lo,second_pt_hi,r_lo,r_hi,"<<fields<<'\n';
  for (const auto &[key,cells]:counts)
  {
    const auto &[h,r,j]=key;
    for (int b=-1;b<8;b++)
    {
      const auto &c=cells[b+1];
      c.check();
      const string label=sample+","+h+","+r+","+j+","+std::to_string(b)+",";
      o<<label<<"total,0,0";write(o,c.total);
      for (size_t i=0;i<thresholds.size();i++){
        o<<label<<"threshold,"<<thresholds[i]<<','<<thresholds[i];write(o,c.cuts[i]);
      }
      auto profile=[&](const char* name,const vector<double>& edges,const vector<Counts>& values) {
        for (size_t i=0;i<values.size();i++){
          o<<label<<name<<','<<edges[i]<<','<<edges[i+1];write(o,values[i]);
        }
      };
      profile("first_pt",ptEdges,c.first);
      profile("second_pt",ptEdges,c.second);
      profile("radius",rEdges,c.radii);
      profile("first_weight",wEdges,c.w1);
      profile("second_weight",wEdges,c.w2);
      for(size_t ir=0;ir+1<coarseR.size();++ir)for(size_t ip=0;ip+1<softEdges.size();++ip){
        u<<label<<softEdges[ip]<<','<<softEdges[ip+1]<<','<<coarseR[ir]<<','<<coarseR[ir+1];
        write(u,c.joint.at(ir*(softEdges.size()-1)+ip));
      }
    }
  }
  o.close();u.close();
}
struct Sample
{
  string name;
  long long input,kept;
  double lo,hi,w;
  bool nominal;
};
inline vector<Sample> read_weights(const fs::path& table)
{
  vector<Sample> samples;
  for(const auto &row:lfmc::read_csv(table.string())) if(row.at("fold")=="all")
  {
    const auto &s=row.at("sample");
    Sample x{s,std::stoll(row.at("events")),std::stoll(row.at("kept")),std::stod(row.at("low")),
             std::stod(row.at("high")),std::stod(row.at("weight_pb")),row.at("nominal")=="1"};
    require(x.input>0 && x.w>0 && std::abs(x.input*x.w/std::stod(row.at("sigma_pb"))-1)<1.e-10,"Wrong exposure "+s);
    require(x.nominal==(s!="Jet8GeV"),"Unexpected nominal sample "+s);
    samples.push_back(x);
  }
  require(samples.size()==5,"Require five frozen samples");
  return samples;
}
} // namespace lftrack
