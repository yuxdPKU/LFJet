// Make an event-level reference jet list before any V0 or track selection.
// The matched trees are read only after selection, for independent validation.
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
namespace {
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
void processRun(int run,const string& jetFile,const string& matchFile,const string& folder,ostream& csv){
  TFile source(jetFile.c_str(),"READ"),audit(matchFile.c_str(),"READ");
  for(auto f:{&source,&audit})require(!f->IsZombie()&&!f->TestBit(TFile::kRecovered),"Damaged input file");
  auto snap=audit.Get<TNamed>("input_snapshot");
  require(snap&&string(snap->GetTitle()).find(jetFile+"\t"+to_string(filesystem::file_size(jetFile))+"\t")!=string::npos,"Source snapshot mismatch");
  auto trigger=audit.Get<TNamed>("jet_selection");
  require(trigger&&string(trigger->GetTitle()).find("{12,15,20,21,22,23,32,33,34}")!=string::npos,"Trigger selection mismatch");
  auto tree=source.Get<TTree>("jettree");require(tree,"Missing jettree");
  map<int,Host> chosen;
  long long total=0,trig=0,pv=0,eligible=0,contained=0,n10=0,n12=0,n10b12=0,nonSVTX=0;
  {
    TTreeReader rd(tree);
    TTreeReaderValue<int> r(rd,"run_id"),id(rd,"event_id"),category(rd,"reco_zvtx_category");
    TTreeReaderValue<bool> has(rd,"reco_has_zvtx");
    TTreeReaderValue<float> z(rd,"reco_zvtx");
    TTreeReaderValue<string> kind(rd,"reco_zvtx_type");
    TTreeReaderArray<int> flags(rd,"gl1_trigger_vector_scaled");
    Jets candidates(rd,"unsubjet04_");
    unordered_set<int> seen;
    while(rd.Next()){
      ++total;
      require(*r==run&&*id>=0,"Invalid source event key");
      auto mask=fired(flags); if(!mask)continue;
      require(seen.insert(*id).second,"Duplicate triggered (run, event) key");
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
      chosen.emplace(*id,h);
    }
  }
  require(total==tree->GetEntries()&&total>0,"Incomplete jettree read");
  // No variable from the following join enters the host selection.
  unordered_set<int> found,os;
  long long rows=0,axes=0,diffPV=0;
  for(auto chan:matched_tree_names){
    auto v=audit.Get<TTree>(chan);require(v,"Missing matched tree "+string(chan));
    rows+=v->GetEntries();if(!v->GetEntries())continue;
    TTreeReader rd(v);
    TTreeReaderValue<int> r(rd,"runNumber"),id(rd,"eventNumber"),jr(rd,"jet_run_id"),ji(rd,"jet_event_id");
    TTreeReaderValue<float> z(rd,"jet_reco_zvtx"),candZ(rd,"primary_vertex_z");
    TTreeReaderArray<int> flags(rd,"jet_gl1_trigger_vector_scaled");
    Jets jets(rd,"jet_unsubjet04_");
    long long n=0;
    while(rd.Next()){
      ++n;require(*r==run&&*jr==run&&*id==*ji,"Inconsistent matched key");
      auto it=chosen.find(*id);
      int ix=-1;bool inside=false;
      auto j=jets.pick(ix,inside);
      if(it==chosen.end())continue;
      const Host &h=it->second;
      require(j&&ix==h.jet_index&&j->pt==h.jet_pt&&j->eta==h.jet_eta&&j->phi==h.jet_phi&&
              *z==h.reco_zvtx&&fired(flags)==h.trigger_mask,"Mismatched reference axis, trigger or jet vertex");
      ++axes;found.insert(*id);
      if(string(chan).find("_os")!=string::npos)os.insert(*id);
      if(!pass_pv(*candZ))++diffPV;
    }
    require(n==v->GetEntries(),"Incomplete candidate tree read");
  }
  auto dest=folder+"/hosts_"+to_string(run)+".root";
  TFile output(dest.c_str(),"CREATE");require(!output.IsZombie(),"Cannot create "+dest);
  TTree hosts("hosts","One accepted data event per run and event ID, no V0 condition");
  Host row;row.book(hosts);
  for(const auto& kv:chosen){row=kv.second;require(hosts.Fill()>=0,"Host write failure");}
  require(hosts.Write()>0,"Host write failure");
  TNamed("source_jet",jetFile.c_str()).Write();
  TNamed("selection","Scaled GL1 OR 12,15,20,21,22,23,32,33,34; finite SVTX jet |z|<10 cm; leading eligible R=0.4 calibrated pT>5; cone containment and PC veto. No V0 requirement.").Write();
  hosts.SetDirectory(nullptr);output.Close();
  TFile check(dest.c_str(),"READ");
  auto saved=check.Get<TTree>("hosts");
  require(saved&&saved->GetEntries()==Long64_t(chosen.size()),"Host verification failed");
  csv<<run<<','<<total<<','<<trig<<','<<nonSVTX<<','<<pv<<','<<eligible<<','<<contained<<','<<chosen.size()<<','<<n10<<','<<n12<<','<<n10b12<<','<<rows<<','<<axes<<','<<found.size()<<','<<os.size()<<','<<diffPV<<endl;
  cout<<"VERIFIED "<<run<<" "<<total<<" "<<chosen.size()<<" "<<n10<<endl;
}
}
int main(int argc,char**argv){
  try{
    if(argc!=5)throw std::runtime_error("Usage: select_jet_hosts MERGE MATCH OUTPUT RUNS.txt");
    std::string dir=argv[3]; std::ifstream list(argv[4]);std::ofstream csv(dir+"/counts.csv");
    if(!list||!csv)throw std::runtime_error("Cannot read list or create counts");
    csv<<"run,events,gl1,missing_or_non_svtx,jet_pvz,jet5,contained,hosts5,hosts10,bit12_5,bit12_10,matched_rows,rows_checked,hosts_any_candidate,hosts_os_candidate,candidate_pv_fail_rows"<<std::endl;
    int run,count=0;while(list>>run){
      const auto suffix=std::to_string(run)+".root";
      processRun(run,std::string(argv[1])+"/all_jet_reco_"+suffix,std::string(argv[2])+"/v0_jet_matched_"+suffix,dir,csv);++count;
    }
    if(!count||!list.eof()||!csv)throw std::runtime_error("Invalid runs or counts");
    return 0;
  }catch(const std::exception&e){std::cerr<<"Jet selection stopped: "<<e.what()<<std::endl;return 1;}
}
