#include <TTree.h>
#include <TFile.h>
#include <fstream>
#include <iostream>
#include <string>
#include <limits>
#include <set>
#include <map>
#include <cmath>
#include <algorithm>
#include <sstream>
#include <vector>
#include <stdexcept>

namespace replay_check {
struct Daughter {
 int tid=0,mid=0;
 bool present=false;
 double weight=0;
 int rows=0;
};
using Key=std::pair<int,int>;
inline std::vector<std::string> split(std::string l){
 std::replace(l.begin(),l.end(),',',' ');
 std::istringstream in(l);std::vector<std::string> w;std::string k;while(in>>k)w.push_back(k);return w;
}
}
void ReplayCheck(const char* reference, const char* hitfile){
 using namespace replay_check;
 TFile file(reference,"READ");
 auto* t=file.Get<TTree>("TrackTruthMatches");if(!t)throw std::runtime_error("Missing reference");
 int run,seg,event,tid;float weight;bool matched;
 t->SetBranchAddress("run",&run);t->SetBranchAddress("segment",&seg);t->SetBranchAddress("event",&event);
 t->SetBranchAddress("truth_track_id",&tid);t->SetBranchAddress("match_weight",&weight);t->SetBranchAddress("has_reco_match",&matched);
 std::map<Key,Daughter> anchors;
 for(Long64_t i=0;i<t->GetEntries();++i){
  if(t->GetEntry(i)<=0 || run!=28 || seg!=0)throw std::runtime_error("Data misalignment");
  auto &d=anchors[{event,tid}];d.present|=matched;d.weight=std::max(double(weight),d.weight);++d.rows;
 }
 std::map<int,std::vector<std::string>> hits;
 std::ifstream g(hitfile);std::string line;std::getline(g,line);
 while(std::getline(g,line)){auto r=split(line);hits.emplace(std::stoi(r[0]),r);}
 std::map<int,int> counts;std::map<int,double> vz;
 std::ifstream e("events.csv");std::getline(e,line);
 std::ofstream joined("joined.csv");
 joined<<line<<",mvtx_g4,intt_g4,tpc_g4\n";
 while(std::getline(e,line)){
  auto r=split(line);
  if(r.size()!=15)throw std::runtime_error("Bad event row");int id=std::stoi(r[2]);
  if(!counts.emplace(id,std::stoi(r[13])).second)throw std::runtime_error("Duplicate event");
  const auto &h=hits.at(id);
  vz[id]=std::stod(r[3]);
  if(std::abs(std::stod(h[1])-vz[id])>1e-5)throw std::runtime_error("Vertex changed");
  joined<<line<<','<<h[3]<<','<<h[4]<<','<<h[5]<<'\n';
 }
 std::ifstream d("daughters.csv");std::getline(d,line);std::set<Key> seen;
 std::ofstream output("compared.csv");output<<line<<",z,original_link,original_max\n";
 int nolookup=0,links=0,same=0,fit=0,official=0;
 while(std::getline(d,line)){
   auto r=split(line);int id=std::stoi(r[2]);if(!counts.count(id))continue;
   if(r.size()!=16)throw std::runtime_error("Bad daughter row");
   const Key key{id,std::stoi(r[3])};
   if(!seen.insert(key).second)throw std::runtime_error("Duplicate daughter");
   if(!anchors.count(key)){++nolookup;continue;}
   const auto &x=anchors.at(key);
   --counts.at(id);
   links+=x.present==(std::stoi(r[14])>0);
   same+=std::stod(r[15])==x.weight;
   fit+=std::stoi(r[13])==std::stod(r[15]);
   official+=std::stoi(r[14])>0;
   output<<line<<','<<vz.at(id)<<','<<x.present<<','<<x.weight<<'\n';
 }
 int expected=0;
 for(auto &[k,v]:counts)if(v!=0)throw std::runtime_error("Incomplete daughters in event "+std::to_string(k));
 for(const auto &[k,x]:anchors) if(counts.count(k.first))++expected;
 if(expected!=int(seen.size())||nolookup!=0) throw std::runtime_error("Incomplete reference");
 std::cout<<"MATCHCHECK events "<<counts.size()<<" daughters "<<seen.size()<<" reference_keys "<<expected<<" presence_agree "<<links<<" max_agree "<<same<<" cluster_max_vs_table_agree "<<fit<<" replay_linked "<<official<<"\n";
}
