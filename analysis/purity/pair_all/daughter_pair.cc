// LFJet Run 29: truth efficiency and candidate-level purity.
// No jet trigger for MB. Regions use truth axes for efficiencies and reconstructed axes for purity.
#include "stream.h"
#include <cmath>
#include <fstream>
#include <cstdio>
#include <map>
#include <algorithm>
#include <cstdint>
#include <limits>
namespace purity {
using namespace lfmc;
using Count=long long;
constexpr int bins=200;
constexpr int nStages=13;
using Row=std::array<Count,nStages>;
// Counts and event-level second moments. A candidate can contribute only once per projection.
struct Sum {Row y{},y2{}; void fill(const Row& row){for(int i=0;i<nStages;i++){y[i]+=row[i];y2[i]+=row[i]*row[i];}}};
struct Reco {
 Channel ch;
 int pdg,id[2],daughter[2],bc[2];unsigned mv[2],it[2];
 float pt,eta,phi,mass,z,legpt[2];
 bool ks;
 Reco(fs::path p,string s,bool k):ch(p,s,"DecayTree"),ks(k){
  auto &r=ch.rows;string h=ks?"K_S0_":"Lambda0_";
  r.field((h+"PDG_ID").c_str(),&pdg);r.field((h+"pT").c_str(),&pt);
  r.field((h+"pseudorapidity").c_str(),&eta);r.field((h+"phi").c_str(),&phi);
  r.field((h+"mass").c_str(),&mass);r.field("primary_vertex_z",&z);
  for(int j=0;j<2;j++){
   string t=j?"track_2_":"track_1_";
   r.field((t+"track_ID").c_str(),id+j);r.field((t+"PDG_ID").c_str(),daughter+j);
   r.field((t+"bunch_crossing").c_str(),bc+j);r.field((t+"MVTX_nHits").c_str(),mv+j);
   r.field((t+"INTT_nHits").c_str(),it+j);r.field((t+"pT").c_str(),legpt+j);
  }
 }
};
struct Saved {Candidate c;bool pt20;};
struct Evt {Event ev; vector<Saved> rows;};

int go(int argc,char**argv){
 require(argc==3,"usage base output");const fs::path d=fs::path(argv[1])/"MB";
 const auto dir=d/"merge/full_40000";
 Reco pi(dir/"all_pipi_reco_29.root","MB",true),ppi(dir/"all_ppi_reco_29.root","MB",false);
 Channel t(dir/"all_mctruth_29.root","MB","truth_v0");
 double vertex[3];Channel links(dir/"all_mc_track_match_29.root","MB","TrackTruthMatches");
 int tid;unsigned rid,nmv;float wt;bool has;
 links.rows.field("truth_track_id",&tid);links.rows.field("reco_track_id",&rid);
 links.rows.field("nMVTX",&nmv);links.rows.field("match_weight",&wt);links.rows.field("has_reco_match",&has);
 std::map<int,Event> events_map;
 using PairKey=std::tuple<int,int,unsigned,unsigned,int,int>;
 std::map<PairKey,bool> pairs;
 int mid;t.rows.field("g4_mother_id",&mid);t.rows.field("g4_decay_vertex_xyz",vertex,3);
 using Key=std::tuple<int,int,unsigned,unsigned>;
 std::map<Key,std::pair<bool,float>> match;
 std::map<std::pair<int,int>,bool> radius;
 std::vector<double> bins{.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.8,2.1,2.4,2.7,3.,4.};
 Count cnt[3][16][7]{},events=0;int now=-1;
 for(int i=0;i<10000;i+=500){
  char filename[80];snprintf(filename,sizeof filename,"matched_%06d_%06d.root",i,i+499);
  read_match((d/"match/full_40000_eta07_z10"/filename).string(),"MB",expected_code,15.,[&](const auto&e,const auto&vs,const auto&){
   require(e.segment==events/1000,"coverage");++events;
   if(e.segment!=now){
    match.clear();radius.clear();now=e.segment;t.begin(now);events_map.clear();pairs.clear();
    links.begin(now);
    for(Count k=0;k<links.count;k++){links.next(); if(has&&nmv&&wt>15)events_map[links.event].links[tid].push_back({rid,wt,true,true});}
    for(Count k=0;k<t.count;k++){t.next();radius[{t.event,mid}]=std::hypot(vertex[0],vertex[1])<4.;}
    for(auto*q:{&pi,&ppi}){
     auto&r=*q;auto&c=r.ch;c.begin(now);
     for(Count k=0;k<c.count;k++){c.next();
      if(!r.mv[0]||!r.mv[1])continue;
      int pdg=r.ks?310:lambda_ks_jet::identify_species(r.daughter[0],r.daughter[1])==lambda_ks_jet::Lambda?3122:-3122;
      const bool hard=r.legpt[0]>.20&&r.legpt[1]>.20;
      for(int j:{0,1})pairs[{c.event,pdg,r.id[j],r.id[1-j],r.daughter[j],r.daughter[1-j]}]|=hard;
      if(r.bc[0]||r.bc[1]||!r.it[0]||!r.it[1]||!(std::abs(r.eta)<1.1)||!in_vertex_window(r.z)||fit_mass_bin(pdg,r.mass)<0)continue;
      auto ids=std::minmax(r.id[0],r.id[1]);auto item=std::make_pair(r.legpt[0]>.20&&r.legpt[1]>.20,r.mass);
      auto ins=match.emplace(Key{c.event,pdg,ids.first,ids.second},item);require(ins.second||ins.first->second==item,"ambiguous");
     }
    }
   }
   for(const auto&v:vs){
    const auto m=unpack(v);double pt=std::hypot(m.px,m.py);
    if(!v.pair||origin(m)!="Primary"||!truth_fiducial(pseudorapidity(m.px,m.py,m.pz),v.truth_production_z)||lambda_ks_jet::v0_pt_bin(pt)<0||pt>=4.||!radius.at({e.event,v.mother_id}))continue;
    int h=v.pdg==310?0:v.pdg==3122?1:2;int b=std::upper_bound(bins.begin(),bins.end(),pt)-bins.begin()-1;
    bool any=false,hard=false;auto &counts=cnt[h][b];
    auto tr=track_pairs(m,events_map[e.event],15.);
    if(tr.pairs.empty()){require(!v.selected,"No MVTX");continue;}
    for(auto &p:tr.pairs){
     auto it=pairs.find({e.event,v.pdg,p.first.id,p.second.id,m.d[0].pdg,m.d[1].pdg});
     if(it!=pairs.end()){any=true;hard|=it->second;}
    }
    ++counts[2];counts[3]+=any;counts[4]+=hard;
    // Keep the legacy anyEta columns for downstream CSV readers.
    counts[5]+=hard;
    if(!v.selected)continue;
    require(any,"selected pair not in saved KFP");
    auto ids=std::minmax(v.reco_id[0],v.reco_id[1]);auto item=match.at({e.event,v.pdg,ids.first,ids.second});require(item.second==v.reco_mass,"mass");
    require(!item.first||hard,"selected hard");counts[6]+=item.first;++counts[0];counts[1]+=item.first;
   }
  });
 }
 require(events==10000000,"coverage");
 std::cout<<"MB "<<events<<" events, no truth daughter eta requirement, code "<<expected_code<<std::endl;
 std::ofstream o(argv[2]);o<<"species,bin,low,high,K_page9,K_with_reco_pt20,all_MVTX,saved_MVTX,saved_MVTX_pt20,saved_MVTX_pt20_anyEta,K_pt20_anyEta\n";
 for(int j=0;j<3;j++)for(int b=0;b<16;b++)o<<(j==0?"Kshort":j==1?"Lambda":"LambdaBar")<<','<<b<<','<<bins[b]<<','<<bins[b+1]<<','<<cnt[j][b][0]<<','<<cnt[j][b][1]<<','<<cnt[j][b][2]<<','<<cnt[j][b][3]<<','<<cnt[j][b][4]<<','<<cnt[j][b][5]<<','<<cnt[j][b][6]<<'\n';
 o.close();require(o.good(),"output");return 0;
}
}
int main(int argc,char**argv)try{return purity::go(argc,argv);}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 2;}

