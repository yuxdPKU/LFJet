#include "jet_mass_spectra.h"
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <cmath>
#include <filesystem>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_set>
#include <stdexcept>
using namespace lambda_ks_jet;
namespace pilotjet {
using namespace std;
void require(bool x,const string &why){if(!x)throw runtime_error(why);}
struct Host {
  int run_id=0,event_id=0,jet_index=-1,eligible_count=0,vertex_category=-1;
  Long64_t source_entry=-1;
  ULong64_t trigger_mask=0;
  float jet_pt=0,jet_eta=0,jet_phi=0,reco_zvtx=0;
  double pc_plus_phi=0,pc_minus_phi=0;
  bool gt10=false, gl1_bit12=false;
  void book(TTree& out){
#define COL(b,c) out.Branch(#b,&b,#b "/" c)
    COL(run_id,"I"); COL(event_id,"I"); COL(source_entry,"L"); COL(trigger_mask,"l");
    COL(gl1_bit12,"O"); COL(vertex_category,"I"); COL(reco_zvtx,"F"); COL(jet_index,"I");
    COL(eligible_count,"I"); COL(jet_pt,"F"); COL(jet_eta,"F"); COL(jet_phi,"F");
    COL(pc_plus_phi,"D"); COL(pc_minus_phi,"D"); COL(gt10,"O");
#undef COL
  }
};
ULong64_t fired(const TTreeReaderArray<int>& flags){
  require(flags.GetSize()==64,"Expected 64 GL1 scaled flags");
  ULong64_t bits=0;
  for(int b:{12,15,20,21,22,23,32,33,34}) if(flags[b]==1) bits|=1ULL<<b;
  return bits;
}
struct Jets {
  TTreeReaderArray<float> e,pt,eta,phi;
  vector<Jet> jets;
  vector<int> index;
  Jets(TTreeReader &r,const string& p):e(r,(p+"e").c_str()),pt(r,(p+"pt_calib").c_str()),
     eta(r,(p+"eta").c_str()),phi(r,(p+"phi").c_str()){}
  optional<Jet> pick(int& idx, bool &contained){
    const auto size=pt.GetSize();
    require(e.GetSize()==size&&eta.GetSize()==size&&phi.GetSize()==size,"Inconsistent R04 jet vectors");
    jets.clear(); index.clear();
    for(size_t i=0;i<size;++i){
      const Jet j{pt[i],eta[i],phi[i]};
      if(eligible_jet(e[i],j)){jets.push_back(j);index.push_back(int(i));}
    }
    contained=false;
    if(jets.empty())return {};
    const auto lead=max_element(jets.begin(),jets.end(),[](const Jet&a,const Jet&b){return a.pt<b.pt;});
    contained=abs(lead->eta)+0.4<=v0_eta_acceptance;
    size_t i=0;
    auto j=pc_reference_jet(jets,0.4,0.4,&i);
    if(j){require(contained&&j->pt==lead->pt,"Reference logic mismatch");idx=index.at(i);}
    return j;
  }
};

void draw(int run,const string& jetFile,const string& out,const vector<int>& counts,const vector<unsigned long long>& randoms){
  TFile source(jetFile.c_str(),"READ");
  require(!source.IsZombie()&&!source.TestBit(TFile::kRecovered),"Damaged input file");
  auto tree=source.Get<TTree>("jettree");require(tree,"Missing jettree");
  vector<Host> hosts[5];
  long long total=0,trig=0,pv=0,eligible=0,contained=0,n10=0,n12=0,n10b12=0,nonSVTX=0;
  {
    TTreeReader rd(tree);
    TTreeReaderValue<int> r(rd,"run_id"),id(rd,"event_id"),category(rd,"reco_zvtx_category");
    TTreeReaderValue<bool> has(rd,"reco_has_zvtx");
    TTreeReaderValue<float> z(rd,"reco_zvtx");
    TTreeReaderValue<string> kind(rd,"reco_zvtx_type");
    TTreeReaderArray<int> flags(rd,"gl1_trigger_vector_scaled");
    Jets candidates(rd,"unsubjet04_");
    tree->SetCacheSize(32000000);
    while(rd.Next()){
      ++total;
      require(*r==run&&*id>=0,"Invalid source event key");
      auto mask=fired(flags); if(!mask)continue;

      ++trig;
      if(!*has||*kind!="SVTX"){++nonSVTX;continue;}
      if(!pass_pv(*z))continue;
      ++pv;
      Host h;bool inside=false;
      auto lead=candidates.pick(h.jet_index,inside);
      eligible+=!candidates.jets.empty();contained+=inside;
      if(!lead)continue;
      h.run_id=run;h.event_id=*id;h.trigger_mask=mask;h.source_entry=rd.GetCurrentEntry();
      h.reco_zvtx=*z;h.vertex_category=*category;h.eligible_count=int(candidates.jets.size());
      h.jet_pt=lead->pt;h.jet_eta=lead->eta;h.jet_phi=lead->phi;
      h.pc_plus_phi=TVector2::Phi_mpi_pi(h.jet_phi+TMath::PiOver2());
      h.pc_minus_phi=TVector2::Phi_mpi_pi(h.jet_phi-TMath::PiOver2());
      h.gt10=h.jet_pt>10; h.gl1_bit12=(mask&(1ULL<<12))!=0;
      n10+=h.gt10;n12+=h.gl1_bit12;n10b12+=h.gl1_bit12&&h.gt10;
      int b=h.jet_pt<=7?0:h.jet_pt<=10?1:h.jet_pt<=15?2:h.jet_pt<=20?3:4; hosts[b].push_back(h);
    }
  }
  require(total==tree->GetEntries()&&total>0,"Incomplete jettree read");

  ofstream pool(out+"/pool.csv"),sel(out+"/draw.csv");
  pool<<"run,entries,jetbin,N\n";
  sel<<"run,event,segment,source_entry,jet_index,trigger_mask,jet_pt,eta,phi,jet_z,pc_plus,pc_minus,jetbin,run_pool,n\n"<<setprecision(17);
  std::unordered_set<int> excluded;std::ifstream in(out+"/exclude");int ev;while(in>>ev)excluded.insert(ev);size_t removed=0;
  for(int b=0;b<5;b++){
   auto& v=hosts[b];long long N=v.size();
   pool<<run<<','<<total<<','<<b<<','<<N<<'\n';
   if(b==4)continue;
   auto before=v.size();
   v.erase(remove_if(v.begin(),v.end(),[&](const Host& h){return excluded.count(h.event_id);}),v.end());
   removed+=before-v.size();N=v.size();
   require(N>=counts.at(b),"Not enough hosts");
   sort(v.begin(),v.end(),[](const Host&a,const Host&b){return a.event_id<b.event_id;});
   for(size_t i=1;i<v.size();i++)require(v[i-1].event_id!=v[i].event_id,"Duplicate host");
   // Circular equal-inclusion sample within run and leading-jet bin. Preserve segment locality.
   size_t start=randoms.at(b)%N;
   for(int i=0;i<counts.at(b);i++){
    auto &h=v[(start+i)%N];sel<<run<<','<<h.event_id<<','<<h.event_id/1000<<','<<h.source_entry<<','<<h.jet_index<<','<<h.trigger_mask<<','<<h.jet_pt<<','<<h.jet_eta<<','<<h.jet_phi<<','<<h.reco_zvtx<<','<<h.pc_plus_phi<<','<<h.pc_minus_phi<<','<<b<<','<<N<<','<<counts[b]<<'\n';
   }
  }
  require(removed==excluded.size(),"pilot exclusions mismatch");
  require(sel.good()&&pool.good(),"host export failed");
}
}

#include <unordered_set>
#include <vector>
#include <sstream>
#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include <iostream>
#include <memory>
#include <iomanip>
#include <stdexcept>
#include <cstring>
void read_track20_pv(const std::string& input, const std::string& kfile, int run_id, const std::string& output) {
  std::ifstream keys(kfile); int e; std::unordered_set<int> wanted; while(keys>>e) wanted.insert(e);
  if(wanted.empty())throw std::runtime_error("empty input");
  std::unique_ptr<TFile> f(TFile::Open(input.c_str(),"READ"));
  if(!f||f->IsZombie()||f->TestBit(TFile::kRecovered))throw std::runtime_error("invalid input "+input);
  auto t=f->Get<TTree>("VertexQA");
  if(!t)throw std::runtime_error("missing VertexQA");
  std::vector<unsigned int> *sk=nullptr,*nt=nullptr;
  std::vector<short>*bc=nullptr;
  std::vector<float> *x=nullptr,*y=nullptr,*z=nullptr;
  int event=-1,run=-1,mode=-1;
  unsigned int key=0;bool passed=false;
  auto addr=[&](const char* name,auto ptr){
    if(t->SetBranchAddress(name,ptr)<0)throw std::runtime_error(name);
    return t->GetBranch(name);
  };
  auto id=addr("event",&event);
  std::vector<TBranch*> cols={addr("passed",&passed),addr("run",&run),addr("mode",&mode),
      addr("selected_svtx_key",&key),addr("svtx_key",&sk),
      addr("svtx_crossing",&bc),addr("svtx_ntracks",&nt),
      addr("svtx_x",&x),addr("svtx_y",&y),addr("svtx_z",&z)};
  std::vector<Long64_t> pos;
  t->SetCacheSize(12000000);
  t->AddBranchToCache("event",true);t->StopCacheLearningPhase();
  for(Long64_t i=0,n=t->GetEntries();i<n;++i){
    if(id->GetEntry(i)<=0)throw std::runtime_error("read failure");
    if(wanted.count(event))pos.push_back(i);
  }
  if(pos.size()!=wanted.size())throw std::runtime_error("count mismatch "+std::to_string(pos.size())+" vs "+std::to_string(wanted.size()));
  t->SetCacheSize(0);
  std::ofstream h(output);h<<std::setprecision(17)<<"event,x,y,z,bc,ntracks,pv_entry,svtx_key\n";
  for(auto i:pos) {
    if(id->GetEntry(i)<=0||!wanted.erase(event))throw std::runtime_error("duplicate event ID");
    for(auto b:cols)if(b->GetEntry(i)<=0)throw std::runtime_error("bad vertex read");
    if(run_id!=run||!passed||mode!=3)throw std::runtime_error("bad run/vertex selection");
    auto j=std::find(sk->begin(),sk->end(),key)-sk->begin();
    if(j>=sk->size()||bc->at(j)!=0||!std::isfinite(x->at(j))||!std::isfinite(y->at(j))||
      !std::isfinite(z->at(j))||std::abs(z->at(j))>=10)throw std::runtime_error("bad vertex");
    h<<event<<","<<x->at(j)<<","<<y->at(j)<<","<<z->at(j)<<","<<bc->at(j)<<","<<nt->at(j)<<","<<i<<","<<key<<"\n";
  }
  if(!wanted.empty()||!h)throw std::runtime_error("incomplete read");
  t->ResetBranchAddresses();
}
