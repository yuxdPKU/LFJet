#pragma once
// Run 29 merged MB truth and daughter links. All comparison numerators use truth bins.
// One segment in memory at a time. Never use the row number as the particle identity.
#include <mc/analysis.h>
#include <include/lfjet_csv.h>
#include <array>
#include <iostream>
#include <mc/manifest.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <set>
#include <memory>
#include <chrono>

namespace lftrack
{
using std::string; using std::vector; namespace fs=std::filesystem;
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
template<class T> T* get(TFile &file,const char* name)
{
  auto* ptr=file.Get<T>(name);
  if(!ptr)throw std::runtime_error(string("Missing ")+name+" in "+file.GetName());
  return ptr;
}
void check_file(TFile &f)
{
  if (f.IsZombie() || f.TestBit(TFile::kRecovered)) throw std::runtime_error(string("Bad ROOT file ")+f.GetName());
}
struct Tree
{
  TTree *t;
  Long64_t pos=0,n;
  Tree(TFile &file,const char* name):t(get<TTree>(file,name)),n(t->GetEntries()){
    t->SetBranchStatus("*",0);
    t->SetCacheSize(16*1024*1024);
  }
  ~Tree(){t->ResetBranchAddresses();}
  template<class T> void field(const char* name,T* p,int len=1){
    auto *leaf=t->GetLeaf(name);
    if(!leaf || leaf->GetLenStatic()!=len || leaf->GetLeafCount())throw std::runtime_error(string("Bad field ")+t->GetName()+"."+name);
    t->SetBranchStatus(name,1);
    if(t->SetBranchAddress(name,p)!=TTree::kMatch)throw std::runtime_error(string("Branch mismatch ")+name);
    t->AddBranchToCache(name);
  }
  void next(){
    if (pos>=n || t->GetEntry(pos++)<=0)throw std::runtime_error(string("Read failed ")+t->GetName()+" row "+std::to_string(pos));
  }
};
struct Channel
{
  TFile file;
  int id=-1,events=0,run=0,seg=-1,event=-1;
  Long64_t first=0,count=0;
  Tree index,rows;
  Channel(const fs::path &path,const string &sample,const char* name):
    file(path.c_str(),"READ"),index(file,"LFJetSegments"),rows(file,name)
  {
    check_file(file);
    require(get<TNamed>(file,"LFJetSample")->GetTitle()==sample &&
            string(get<TNamed>(file,"LFJetCode")->GetTitle())==lfmc::expected_code,"Merged provenance mismatch");
    index.field("segment",&id);index.field("events",&events);
    index.field(("first_"+string(name)).c_str(),&first);
    index.field(("count_"+string(name)).c_str(),&count);
    rows.field("run",&run);rows.field("segment",&seg);rows.field("event",&event);
  }
  void begin(int key){
    index.next();
    require(id==key && first==rows.pos && count>=0 && first+count<=rows.n && events==1000,"Invalid segment metadata");
  }
  void next(){
    rows.next();
    require(run==29 && seg==id && event>=0,"Segment/entry mismatch");
  }
};

template<typename T> struct Vec {
  vector<T> data;
  vector<T>* ptr=&data;
  void bind(Tree& tree,const char* key){
    tree.t->SetBranchStatus(key,1);
    require(tree.t->SetBranchAddress(key,&ptr)==TTree::kMatch,key);
    tree.t->AddBranchToCache(key);
  }
  T at(int i) const { require(ptr && ptr->size()==2,"expected two daughters");return ptr->at(i); }
};
struct Link {unsigned rid; float weight; unsigned mvtx, intt; bool valid; short bc;};
struct Event { double z; std::map<int,vector<Link>> links; std::set<int> mids;};
struct Flags {
  bool min2=false,min3=false,s2=false,s3=false,leg=false,ilegs=false;
  bool bare=false, pair=false, intt=false,anySi=false,mvtx=false,both=false,sameBC=false,bothBC0=false;
  Flags(const vector<Link>& x,const vector<Link>&y){
    for(const auto &a:x)for(const auto &b:y)if(a.rid!=b.rid){
      bare=true;
      if(a.weight<=15||b.weight<=15)continue;
      pair=true;
      leg |= (a.mvtx>0 || b.mvtx>0);
      ilegs |= (a.intt>0 || b.intt>0);
      min2 |= (a.mvtx>=2 && b.mvtx>=2);
      min3 |= (a.mvtx>=3 && b.mvtx>=3);
      s2 |= (a.mvtx>=2 && b.mvtx>=2 && a.intt && b.intt);
      s3 |= (a.mvtx>=3 && b.mvtx>=3 && a.intt && b.intt);
      if(a.intt&&b.intt)intt=true;
      if((a.mvtx||a.intt)&&(b.mvtx||b.intt))anySi=true;
      if(a.mvtx&&b.mvtx){
        mvtx=true;
        if(a.valid&&b.valid&&a.bc==b.bc)sameBC=true;
        if(a.intt&&b.intt){
          both=true;
          if(a.valid&&b.valid&&a.bc==0&&b.bc==0)bothBC0=true;
        }
      }
    }
  }
};
// All distances in cm. One mother per decay. Sum counts before squaring within each event.
using Key=std::tuple<int,std::string,int,int>;
using Count=std::array<long long,22>;
struct Moments {Count n{},q{};};
struct Sum {
 std::map<Key, Moments> data;
 std::map<int,std::map<Key,Count>> batch;
 void fill(int ev,int h,const string& a,int i,int j,const Count& n){
  auto& y=batch[ev][Key{h,a,i,j}];
  for(size_t k=0;k<n.size();++k)y[k]+=n[k];
 }
 void flush(){
  for(const auto&[ev,rows]:batch)for(const auto&[key,v]:rows){
   auto &d=data[key];for(size_t k=0;k<v.size();++k){d.n[k]+=v[k];d.q[k]+=v[k]*v[k];}
  }
  batch.clear();
 }
};
void write(const fs::path&p,const Sum &hist,bool cluster){
 std::ofstream out(p);out.exceptions(std::ios::badbit|std::ios::failbit);
 out<<"species,axis,bin,group";
 // The reference columns are kept independent of the LFJet eta acceptance.
 const std::array<string,22> cols{"T","M","anySi","V","I","S","VsameBC","SBC0","A","VsameBC_truePt20",
   "anyleg","two","three","stwo","sthree","ileg",
   "ref_M","ref_anySi","ref_S","ref_VsameBC","ref_SBC0","ref_VsameBC_truePt20"};
 const vector<int> pick=cluster?vector<int>{0,1,10,3,11,12,5,13,14,15,8}:
                                 vector<int>{0,1,2,3,4,5,6,7,8,9,16,17,18,19,20,21};
 for(int b:pick)out<<','<<cols[b]<<','<<cols[b]<<"2";
 out<<'\n';
 const std::array<string,3> names{"Kshort","Lambda","LambdaBar"};
 for(const auto&[k,v]:hist.data){
  const auto &[h,a,i,j]=k;
  if(cluster && !(a=="full"||a=="pt"||a=="eta"||a=="R"||a=="radial"||
         a=="note"||a=="note_z10"||a=="note_z10_prompt"||a=="poly"||
         a=="lfshort"||a=="band_total"))continue;
  out<<names.at(h)<<','<<a<<','<<i<<','<<j;
  for(int z:pick)out<<','<<v.n[z]<<','<<v.q[z];
  out<<'\n';
 }
 out.close();
}
const vector<double> bins{.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.8,2.1,2.4,2.7,3.,4.};
const vector<double> radii{0.,1.,2.,2.523,3.336,4.148,4.426,7.1844,7.7284,9.6764,10.2584,15.,25.};
int locate(const vector<double>& edges,double x){return int(std::upper_bound(edges.begin(),edges.end(),x)-edges.begin())-1;}
void scan(const fs::path &folder,int count,const fs::path& output,const fs::path& cluster_output){
  Sum hist;
  const double eta_max=lambda_ks_jet::v0_eta_acceptance;
  const vector<double> eta_edges{-1.1,-.9,-.7,-.5,-.3,-.1,.1,.3,.5,.7,.9,1.1};
  require(eta_max==eta_edges.back(),"update displayed mother eta bins");
  require(count>0 && count<=10000,"invalid exposure");
  require((!output.empty()||!cluster_output.empty()) && output!=cluster_output,"invalid output paths");
  for(const auto &p:{output,cluster_output})if(!p.empty())require(!fs::exists(p),"output already exists");
  Vec<int> tids,pdgs;Vec<float> dx,dy,dz;
  double z=0,xyz[3]{},decay[3]{};bool has=false;
  int id=0;bool matched=false,target=false,valid=false;short bc=0;unsigned mv=0,it=0,rid=0; float weight=0;
  lfmc::Mother m{};
  Channel j(folder/"all_mctruth_29.root","MB","truth_jet");
  Channel v(folder/"all_mctruth_29.root","MB","truth_v0");
  Channel l(folder/"all_mc_track_match_29.root","MB","TrackTruthMatches");
  require(j.index.n==10000 && l.index.n==j.index.n && v.index.n==j.index.n,"full MB exposure required");
  j.rows.field("truth_pv_z",&z);j.rows.field("has_truth_pv",&has);
  auto &u=v.rows;
  u.field("g4_mother_id",&m.id);u.field("g4_mother_pdg",&m.pdg);u.field("g4_primary_id",&m.primary_id);
  u.field("g4_parent_id",&m.parent_id);u.field("g4_parent_pdg",&m.parent_pdg);u.field("xi_origin",&m.xi_origin);
  u.field("g4_mother_px",&m.px);u.field("g4_mother_py",&m.py);u.field("g4_mother_pz",&m.pz);u.field("g4_mother_e",&m.e);
  u.field("g4_decay_vertex_xyz",decay,3);u.field("g4_production_vertex_xyz",xyz,3);u.field("g4_target_decay",&target);
  tids.bind(u,"g4_daughter_ids");pdgs.bind(u,"g4_daughter_pdgs");
  dx.bind(u,"g4_daughter_px");dy.bind(u,"g4_daughter_py");dz.bind(u,"g4_daughter_pz");
  auto &r=l.rows;
  r.field("truth_track_id",&id);r.field("reco_track_id",&rid);r.field("match_weight",&weight);
  r.field("has_reco_match",&matched);r.field("nMVTX",&mv);r.field("nINTT",&it);
  r.field("bunch_crossing",&bc);r.field("bunch_crossing_valid",&valid);
  long long input=0;
  for(int s=0;s<count;s++){
    j.begin(s);v.begin(s);l.begin(s);require(j.count==1000,"event exposure");
    std::map<int,Event> ev;
    for(int k=0;k<j.count;k++){
      j.next();require(has && std::isfinite(z),"missing truth vertex");
      require(ev.emplace(j.event,Event{z,{},{}}).second,"duplicate event");
      ++input;
    }
    for(int k=0;k<l.count;k++){
      l.next();auto [p,fresh]=ev.at(l.event).links.try_emplace(id);
      if(!matched){require(fresh && weight==0 && rid==std::numeric_limits<unsigned>::max(),"bad placeholder");continue;}
      require((fresh || !p->second.empty()) && std::isfinite(weight) && weight>=0 && rid!=std::numeric_limits<unsigned>::max(),"bad link");
      for(const auto&q:p->second)require(q.rid!=rid,"duplicate link");
      p->second.push_back({rid,weight,mv,it,valid,bc});
    }
    for(int k=0;k<v.count;k++){
      v.next();auto &e=ev.at(v.event);require(target && e.mids.insert(m.id).second,"invalid or duplicate mother");
      const int h=m.pdg==310?0:m.pdg==3122?1:m.pdg==-3122?2:-1;
      require(h>=0 && tids.at(0)!=tids.at(1),"bad decay");
      for(int i=0;i<2;++i)m.d[i]={tids.at(i),pdgs.at(i),dx.at(i),dy.at(i),dz.at(i),0};
      const int first=h==0?211:h==1?2212:-2212,second=h==2?211:-211;
      require((m.d[0].pdg==first&&m.d[1].pdg==second)||(m.d[1].pdg==first&&m.d[0].pdg==second),"PDG mismatch");
      bool primary=(m.id!=0&&m.id==m.primary_id)||(h==0&&std::abs(m.parent_pdg)==311&&m.parent_id==m.primary_id&&m.parent_id!=0);
      if(!primary)continue;
      const double pt=std::hypot(m.px,m.py);
      if(!(pt>=.5 && pt<5))continue;
      require(m.e>std::abs(m.pz),"unphysical four-vector");
      const double y=std::atanh(m.pz/m.e);
      const Flags g(e.links.at(m.d[0].id),e.links.at(m.d[1].id));
      // Here xi_root is immaterial: only G4 primary Lambda enters this point.
      const bool prompt=lfmc::origin(m)=="Primary";
      const double eta=lfmc::pseudorapidity(m.px,m.py,m.pz);
      // T has no eta restriction. A, matching and silicon all use mother eta only.
      const bool acc=std::abs(eta)<eta_max;
      const auto ptbin=lambda_ks_jet::v0_pt_bin(pt);
      const bool z10=std::abs(xyz[2])<=10.;
      const bool both20=std::hypot(m.d[0].px,m.d[0].py)>=.20&&std::hypot(m.d[1].px,m.d[1].py)>=.20;
      const Count n={1,acc&&g.pair,acc&&g.anySi,acc&&g.mvtx,acc&&g.intt,acc&&g.both,
        acc&&g.sameBC,acc&&g.bothBC0,acc,acc&&g.sameBC&&both20,
        acc&&g.leg,acc&&g.min2,acc&&g.min3,acc&&g.s2,acc&&g.s3,acc&&g.ilegs,
        g.pair,g.anySi,g.both,g.sameBC,g.bothBC0,g.sameBC&&both20};
      auto put=[&](const string& tag,int i=-1,int j=-1){hist.fill(v.event,h,tag,i,j,n);};
      const int ib=locate(bins,pt);
      if(pt>=.5&&pt<4&&std::abs(y)<1){
       put("note",ib);
       if(z10)put("note_z10",ib);
       if(z10&&prompt)put("note_z10_prompt",ib);
       if(z10&&std::abs(y)<=.5&&pt>=.6&&pt<=3.99999)put("poly",ib);
      }
      if(!(prompt&&ptbin>=0&&z10))continue;
      const double xy=std::hypot(decay[0]-xyz[0],decay[1]-xyz[1]);
      const double ell=std::hypot(xy,decay[2]-xyz[2]);
      const double r=std::hypot(decay[0],decay[1]);
      const int zone=locate(radii,r);
      require(std::isfinite(ell)&&std::isfinite(r)&&ell>=xy&&zone>=0,"invalid decay");
      put("full");put("pt",ptbin);
      if(acc){
        const int etabin=locate(eta_edges,eta);
        require(etabin>=0 && etabin+1<int(eta_edges.size()),"eta outside displayed bins");
        put("eta",etabin);put("R_eta",zone,etabin);
      }
      if(pt<4) put("lfshort",ib);
      put("L3D",std::min(200,int(ell*4)));put("Lxy",std::min(200,int(xy*4)));
      put("R",std::min(200,int(r*10)));
      put("radial",zone);put("radial_pt",zone,ptbin);
      put("L3D_pt",std::min(60,int(ell*2)),ptbin);
      put("Lxy_pt",std::min(60,int(xy*2)),ptbin);
      put("R_z",zone,std::clamp(int(std::floor((decay[2]+30.)/2)),0,30));
      put("Rorigin",std::min(100,int(100*std::hypot(xyz[0],xyz[1]))));
      // Detector boundaries refer to detector radius, not displacement from the primary.
      put("RminusXY",std::clamp(int(std::floor((r-xy)*100.+50.)),0,100));
      put("band",r<2.523?0:r<4.426?1:2,ptbin);
      put("band_total",r<2.523?0:r<4.426?1:2);
    }
    hist.flush();
    if((s+1)%500==0||s==0)std::cout<<"processed "<<s+1<<" segments, "<<input<<" events\n"<<std::flush;
  }
  require(input==1000LL*count,"exposure mismatch");
  if(count==10000){
    for(auto*ch:{&j,&v,&l})require(ch->rows.pos==ch->rows.n,"incomplete rows");
  }
  if(!output.empty())write(output,hist,false);
  if(!cluster_output.empty())write(cluster_output,hist,true);
}
} // namespace lftrack
