#include <array>
#include <map>
#include <cmath>
using Bins=std::array<std::array<long long,7>,15>;
std::map<int,Bins> cut;
#include <TSystem.h>
#include <TROOT.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <phool/recoConsts.h>





#include "counts.cc"
class CountOK:public SubsysReco{public: unsigned n=0;CountOK():SubsysReco("CheckEvents"){}int process_event(PHCompositeNode*)override{++n;return 0;}};
void Pilot(int files=1, int first=1,bool enriched=false){
 auto *se=Fun4AllServer::instance();
 auto *in=new Fun4AllDstInputManager("input");
 auto *rc=recoConsts::instance();rc->set_IntFlag("RUNNUMBER",29);
 const std::string src="/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_"+std::string(enriched?"MBenriched":"MBonly");
 for(int i=first;i<first+files;i++){
  std::string f=src+Form("/DST/lambdaKshort_DST_%06d.root",i);in->AddFile(f);
 }
 in->BranchSelect("*",0);
 for(auto k:{"G4TruthInfo","SvtxTrackMap","SvtxVertexMap","PHG4ParticleSvtxMap","SvtxPHG4ParticleMap","Sync","EventHeader","SiliconTrackSeedContainer","TpcTrackSeedContainer","SvtxTrackSeedContainer"})in->BranchSelect(std::string("*")+k+"*",1);
 se->registerInputManager(in);
 for(bool ks:{true,false}){
  auto *g = new ResonanceGeometricAcceptance(ks?"Ks":"Lambda");
  g->setOutputFilename(ks?"K_S0.root":"Lambda0.root");
  g->setMotherName(ks?"K_S0":"Lambda0");g->setMotherPDGID(ks?310:3122);
  if(ks)g->setDaughterPDGIDs({211,-211});else g->setDaughterPDGIDs({-211,2212});
  g->includeConjugate(!ks);g->setDaughterMinPt(.2);
  g->setTruthWeightThreshold(15);g->Verbosity(0);
  se->registerSubsystem(g);
 }
 CountOK* ok=new CountOK();se->registerSubsystem(ok);
 auto status=se->run(files*1000);se->End();
 std::cout<<"CHECK events "<<ok->n<<" status "<<status<<std::endl;
 if(ok->n!=files*1000||status!=0)gSystem->Exit(20);
 for(std::string n:{"K_S0","Lambda0"}){
   TFile p((n+".root").c_str(),"READ");
   std::string ref=src+Form("/geometricAcceptance/%s_geo_acceptance_%06d.root",n.c_str(),first);
   std::unique_ptr<TFile> other;
   if(enriched&&files==1)other.reset(TFile::Open(ref.c_str(),"READ"));
   for(const auto*which:{"_all_candidates_vspT","_passing_candidates_vspT"}){
    const auto key=n+which;
    auto *h=p.Get<TH1F>(key.c_str()); if(!h)gSystem->Exit(21);
    auto *refh=other?other->Get<TH1F>(key.c_str()):nullptr;
    if(other&&!refh)gSystem->Exit(22);
    std::cout<<"HIST "<<key;
    for(int b=1;b<=15;b++)std::cout<<" "<<h->GetBinContent(b);
    std::cout<<std::endl;
    if(refh)for(int b=1;b<=15;b++)if(refh->GetBinContent(b)!=h->GetBinContent(b))std::cout<<"DIFF "<<key<<" "<<b<<" "<<h->GetBinContent(b)<<" "<<refh->GetBinContent(b)<<std::endl;
   }
 }
 for(auto&kv:cut)for(int i=0;i<15;i++){std::cout<<"BRIDGE "<<kv.first<<" "<<i;for(auto n:kv.second[i])std::cout<<" "<<n;std::cout<<std::endl;}
 gSystem->Exit(0);
}
int main(int argc,char**argv){gROOT->SetBatch(kTRUE);gROOT->SetName("Rint");Pilot(std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3]));return 0;}
