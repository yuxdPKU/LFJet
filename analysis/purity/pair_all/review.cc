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
// Same strict, double-precision endpoints as matching/plot_v0_jet.C.
constexpr double ksLow=0.475, ksHigh=0.512, lambdaLow=1.110, lambdaHigh=1.122;
inline bool signal_mass(int pdg, double m){
 return pdg==310 ? (m>ksLow && m<ksHigh) : (m>lambdaLow && m<lambdaHigh);
}
constexpr int nStages=20;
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
struct Raw {
 Reco pi,ppi;Channel t,l;
 int id,tid,pid;bool has,valid,target;short bc;unsigned rid,mv,it;float wt;
 Mother m{};double xyz[3];Vec<int> ds,pdgs;
 std::map<int,Evt> evs;
 // match_events omits unmatched truth outside the mother acceptance.
 // Add these mothers to T from truth_v0, including those with no reco row.
 struct OutsideMother { int pdg,pt_bin; double eta,phi; };
 std::map<int,vector<OutsideMother>> outside;
 Count before[3]{},pass[3]{},nchecked=0;
 int seg=-1;
 Raw(fs::path folder,string sample):
  pi(folder/"all_pipi_reco_29.root",sample,true),ppi(folder/"all_ppi_reco_29.root",sample,false),
  t(folder/"all_mctruth_29.root",sample,"truth_v0"),l(folder/"all_mc_track_match_29.root",sample,"TrackTruthMatches"){
  for(auto c:{&pi.ch,&ppi.ch,&t,&l})require(c->index.n==10000,"Wrong number of segments");
  auto&r=l.rows;
  r.field("truth_track_id",&tid);r.field("reco_track_id",&rid);r.field("match_weight",&wt);
  r.field("has_reco_match",&has);r.field("bunch_crossing",&bc);r.field("bunch_crossing_valid",&valid);
  r.field("nMVTX",&mv);r.field("nINTT",&it);
  auto &u=t.rows;
  u.field("g4_mother_id",&m.id);u.field("g4_mother_pdg",&m.pdg);u.field("g4_primary_id",&m.primary_id);
  u.field("g4_parent_id",&m.parent_id);u.field("g4_parent_pdg",&m.parent_pdg);u.field("xi_origin",&m.xi_origin);
  u.field("g4_mother_px",&m.px);u.field("g4_mother_py",&m.py);u.field("g4_mother_pz",&m.pz);
  u.field("g4_production_vertex_xyz",xyz,3);u.field("g4_target_decay",&target);
  ds.bind(u,"g4_daughter_ids");pdgs.bind(u,"g4_daughter_pdgs");
 }
 void finish(){
  require(evs.empty()&&outside.empty()&&seg==9999,"event join incomplete");
  for(auto c:{&pi.ch,&ppi.ch,&t,&l})require(c->rows.pos==c->rows.n,"incomplete raw input");
 }
 void load(int s){
  require(evs.empty()&&outside.empty()&&seg+1==s,"missing event in match_events");seg=s;
  for(auto *q:{&pi,&ppi}){
   auto &r=*q;auto &c=r.ch;
   c.begin(seg);
   for(Count i=0;i<c.count;i++){
    c.next();
    require(r.id[0]>=0&&r.id[1]>=0&&r.id[0]!=r.id[1],"bad reco IDs");
    int pdg=310;
    if(!r.ks){
     const auto sign=lambda_ks_jet::identify_species(r.daughter[0],r.daughter[1]);
     require(sign!=lambda_ks_jet::Combined,"missing proton");
     pdg=sign==lambda_ks_jet::Lambda?3122:-3122;
    }
    Candidate a{pdg,{unsigned(r.id[0]),unsigned(r.id[1])},{r.daughter[0],r.daughter[1]},true,
      r.mv[0]&&r.it[0]&&r.mv[1]&&r.it[1],r.pt,r.eta,r.phi,r.mass,r.z};
    // Test BC0 last; keep every selected opposite-sign candidate, including clones.
    if(mass_bin(a)<0 || !(std::abs(a.primary_vertex_z)<10.) || lambda_ks_jet::v0_pt_bin(a.pt)<0)continue;
    int h=pdg==310?0:pdg==3122?1:2;
    ++before[h];
    if(r.bc[0]||r.bc[1])continue;
    ++pass[h];evs[c.event].rows.push_back({a,r.legpt[0]>.20 && r.legpt[1]>.20});
   }
  }
  l.begin(seg);
  for(Count i=0;i<l.count;++i){
   l.next();
   if(!has||!(wt>15.f)||!valid||bc!=0||!mv||!it)continue;
   auto it0=evs.find(l.event);if(it0==evs.end())continue;
   require(std::isfinite(wt),"bad weight");
   it0->second.ev.links[tid].push_back({rid,wt,true,true});
  }
  t.begin(seg);
  for(Count i=0;i<t.count;++i){
   t.next();
   const int pt_bin=lambda_ks_jet::v0_pt_bin(std::hypot(m.px,m.py));
   if(target && pt_bin>=0 && in_vertex_window(xyz[2]) && origin(m)=="Primary"){
    const double eta=pseudorapidity(m.px,m.py,m.pz);
    require(std::isfinite(eta),"non-finite truth mother eta");
    if(std::abs(eta)>=lambda_ks_jet::v0_eta_acceptance)
     outside[t.event].push_back({m.pdg,pt_bin,eta,std::atan2(m.py,m.px)});
   }
   auto it0=evs.find(t.event);if(it0==evs.end())continue;
   auto&e=it0->second.ev;
   if(e.links.empty()||!e.links.count(ds.at(0))||!e.links.count(ds.at(1)))continue;
   require(target&&ds.at(0)!=ds.at(1),"invalid decay");
   for(int a=0;a<2;a++)m.d[a]={ds.at(a),pdgs.at(a),0,0,0,0};
   m.production_z=xyz[2];e.mothers.push_back(m);
  }
 }
};
static int species_number(int pdg){return pdg==310?0:pdg==3122?1:pdg==-3122?2:throw std::runtime_error("pdg");}
static int eb(double eta){return std::clamp(int(std::floor((eta+1.1)*5.)),0,10);}
const char* groups[]={"MB","Inclusive","JC5","PC5","PCplus5","PCminus5","Outside5","JC10","PC10","PCplus10","PCminus10","Outside10"};
using Key=std::array<int,4>; // region, species, axis, bin
struct Hist {
 std::map<Key,Sum> sums;
 std::map<Key,Row> this_event;
 void end(){for(auto &v:this_event)sums[v.first].fill(v.second);this_event.clear();}
 void add(const int h,int cone,bool ref,float jp,double dr,bool isMB,bool slice,
          int pt,int eta,int mass,const Row& r,bool signal=false){
  auto put=[&](int z){
   auto axis=[&](int a,int b){
    auto &w=this_event[{z,h,a,b}];
    // Truth efficiencies never use a reco signal window. Keep the full mass
    // spectrum including sidebands and store wide counts as a separate audit.
    for(int i=0;i<6;i++)w[i]+=r[i];
    for(int i=6;i<13;i++){
     if(a==3 || signal)w[i]+=r[i];
     w[i+7]+=r[i];
    }
   };
   axis(0,pt);if(eta>=0)axis(1,eta);axis(2,0);if(mass>=0)axis(3,mass);
  };
  if(isMB)put(0);
  if(!slice)return;
  put(1);
  if(ref)for(int j:{2,7}){
   if(j==7&&!(jp>10.))continue;
   if(cone==1)put(j);
   if(cone==2||cone==3){put(j+1);put(j+cone);}
   if(dr>0.4)put(j+4);
  }
 }
 void save(const fs::path& fn,const string& sample){
  std::ofstream o(fn);o.exceptions(std::ios::badbit|std::ios::failbit);
  o<<"sample,region,species,axis,bin";
  const char* cols[]={"T","A","Pair","S","F","M","all","matched","remaining","prompt","best","outside_truth","both_pt20",
   "all_wide","matched_wide","remaining_wide","prompt_wide","best_wide","outside_truth_wide","both_pt20_wide"};
  static_assert(std::size(cols)==nStages);
  for(auto c:cols)o<<","<<c<<","<<c<<"2";
  o<<"\n";
  for(auto &[k,v]:sums){
   auto &[z,h,a,b]=k;
   o<<sample<<","<<groups[z]<<","<<(h==0?"Kshort":h==1?"Lambda":"LambdaBar")<<","<<(a==0?"pt":a==1?"eta":a==2?"all":"mass")<<","<<b;
   const auto&w=v.y;
   require(w[6]==w[7]+w[8]&&w[7]>=w[9]&&w[7]>=w[10]&&w[8]>=w[11]&&w[6]>=w[12],"reco nesting");
   for(int i=6;i<13;i++)require(w[i]<=w[i+7] && (a!=3 || w[i]==w[i+7]),"window nesting");
   require(w[13]==w[14]+w[15],"wide mass partition");
   require(w[0]>=w[1]&&w[1]>=w[2]&&w[2]>=w[3]&&w[3]>=w[4]&&w[2]==w[5],"truth nesting");
   for(int j=0;j<nStages;j++)o<<","<<w[j]<<","<<v.y2[j];
   o<<"\n";
  }
  o.close();
 }
};
int go(int argc,char**argv){
 require(argc==4,"usage BASE SAMPLE OUTPUT");
 const fs::path base=argv[1];const string s=argv[2];
 const std::map<string,std::pair<double,double>> edges{{"MB",{0,10}},{"Jet10GeV",{10,14}},{"Jet12GeV",{14,21}},{"Jet20GeV",{21,32}}};
 auto [low,high]=edges.at(s);bool mb=s=="MB";auto dir=base/s;
 std::cout<<"Purity only: strict mass windows (GeV) Kshort ("<<ksLow<<","<<ksHigh<<") Lambda and anti-Lambda ("<<lambdaLow<<","<<lambdaHigh<<")"<<std::endl;
 std::cout<<"Input code "<<expected_code<<"; T before mother eta; A=mother |eta|<1.1; tracking=Pair/A; selection=F/Pair; total=F/T"<<std::endl;
 Raw raw(dir/"merge/full_40000",s);Hist hist;
 Count input=0,kept=0,selected=0,matched=0,best=0,checkOS=0;
 for(int st=0;st<10000;st+=500){
  char fn[100];std::snprintf(fn,sizeof(fn),"matched_%06d_%06d.root",st,st+499);
  read_match((dir/"match/full_40000_eta07_z10"/fn).string(),s,expected_code,15.,[&](const MatchEvent&e,const auto&vs,const auto&os){
   require(e.segment==input/1000,"bad event coverage");
   if(e.segment!=raw.seg)raw.load(e.segment);
   ++input;bool keep=e.lead_truth_pt>=low&&e.lead_truth_pt<high;
   kept+=keep;
   const auto it=raw.evs.find(e.event);
   const lambda_ks_jet::Jet jt{e.truth_jet_pt,e.truth_jet_eta,e.truth_jet_phi},jr{e.reco_jet_pt,e.reco_jet_eta,e.reco_jet_phi};
   const Ref ref=e.reco_ref?Ref(jr):std::nullopt;
   std::set<std::array<unsigned,2>> canonical;
   // The eta plot is confined to |eta|<1.1. Never clamp outer entries into its edge bins.
   const auto outer=raw.outside.find(e.event);
   if(outer!=raw.outside.end()){
    Row denominator{};denominator[0]=1;
    for(const auto &m:outer->second){
     const double dr=e.truth_ref?lambda_ks_jet::jet_pair(m.eta,m.phi,jt).dr:NAN;
     hist.add(species_number(m.pdg),Outside,e.truth_ref,e.truth_jet_pt,dr,mb,keep,m.pt_bin,-1,-1,denominator);
    }
    raw.outside.erase(outer);
   }
   for(const auto&v:vs){
    auto m=unpack(v);double eta=pseudorapidity(v.px,v.py,v.pz);
    if(!truth_fiducial(eta,v.truth_production_z))continue;
    if(v.selected&&lambda_ks_jet::v0_pt_bin(v.reco_pt)>=0){
     auto ids=std::minmax(v.reco_id[0],v.reco_id[1]);
     require(canonical.insert({ids.first,ids.second}).second,"duplicate canonical pair");
    }
    int bt=lambda_ks_jet::v0_pt_bin(std::hypot(v.px,v.py));
    if(bt<0||origin(m)!="Primary")continue;
    // This leg counts fiducial mothers in both T and A. No truth daughter cuts.
    Row x{};x[0]=x[1]=1;x[2]=x[5]=v.pair;x[3]=v.silicon_pair;x[4]=v.selected;
    auto dr=e.truth_ref?lambda_ks_jet::jet_pair(eta,std::atan2(v.py,v.px),jt).dr:NAN;
    hist.add(species_number(v.pdg),v.truth_region,e.truth_ref,e.truth_jet_pt,dr,mb,keep,bt,eb(eta),-1,x);
   }
   int rawCone=0;
   if(it!=raw.evs.end()){
    const auto&evt=it->second.ev;
    for(const auto &r:it->second.rows){
     const auto&c=r.c;int h=species_number(c.pdg);
     int b=mass_bin(c),p=lambda_ks_jet::v0_pt_bin(c.pt);
     require(b>=0&&b<bins&&p>=0,"bad reco bin");
     bool ok=false,prompt=false,any=false;
     for(const auto&m:evt.mothers){
      if(m.pdg!=c.pdg||score(c,m,track_pairs(m,evt,15))<0)continue;
      any=true;
      if(!truth_fiducial(pseudorapidity(m.px,m.py,m.pz),m.production_z))continue;
      ok=true;prompt|=origin(m)=="Primary";
     }
     auto ids=std::minmax(c.id[0],c.id[1]);
     const bool exact=ok&&canonical.erase({ids.first,ids.second});
     ++selected;matched+=ok;best+=exact;
     Row x{}; x[6]=1;x[7]=ok;x[8]=!ok;x[9]=prompt;x[10]=exact;x[11]=any&&!ok;x[12]=r.pt20;
     float tmp=0;int reg=lfmc::cone(ref,c.eta,c.phi,tmp);rawCone+=reg!=0;
     auto dr=ref?lambda_ks_jet::jet_pair(c.eta,c.phi,jr).dr:NAN;
     hist.add(h,reg,e.reco_ref,e.reco_jet_pt,dr,mb,keep,p,eb(c.eta),b,x,signal_mass(c.pdg,c.mass));
    }
    raw.evs.erase(it);
   }
   require(canonical.empty(),"lost matched candidate");
   int known=0;for(const auto&o:os)known+=o.selected&&lambda_ks_jet::v0_pt_bin(o.pt)>=0;
   require(known==rawCone,"raw selection differs from stored cone OS");checkOS+=rawCone;
   hist.end();
  });
  require(input==Count(st+500)*1000,"block exposure");
  std::cout<<"read "<<input<<" events, "<<selected<<" selected"<<std::endl;
 }
 raw.finish();require(input==10000000,"bad exposure");
 std::cout<<"SUMMARY "<<s<<" "<<input<<" "<<kept<<" "<<selected<<" "<<matched<<" "<<best<<" "<<checkOS<<std::endl;
 for(int i=0;i<3;i++)std::cout<<"BC "<<i<<" "<<raw.before[i]<<" "<<raw.pass[i]<<std::endl;
 hist.save(argv[3],s);return 0;
}
}
int main(int argc,char**argv)try{return purity::go(argc,argv);}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 2;}
