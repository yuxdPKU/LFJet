// Run 29, highest |eta|<=0.7 R=0.4 truth jet for an alternate diagnostic.
#include <TTree.h>
#include <TBranch.h>
#include <TFile.h>
#include <TError.h>
#include <jetbase/JetContainer.h>
#include <jetbase/Jet.h>
#include <phhepmc/PHGenIntegral.h>
#include <ffaobjects/EventHeader.h>
#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>
#include <array>
using namespace std;
void require(bool ok,string const& msg){if(!ok)throw runtime_error(msg);}
int main(int argc,char **argv)try{
 gErrorIgnoreLevel=kError;
 require(argc==3,"usage: scan list.tsv output.tsv");
 ifstream in(argv[1]);ofstream out(argv[2]);out.exceptions(ios::badbit|ios::failbit);
 string sample,path;int segment;int files=0;
 while(in>>sample>>segment>>path){
  TFile f(path.c_str(),"READ"); require(!f.IsZombie()&&!f.TestBit(TFile::kRecovered),path);
  auto* t=f.Get<TTree>("T");auto* r=f.Get<TTree>("T1");
  require(t&&r&&t->GetEntries()==1000&&r->GetEntries()==1,"entry count "+path);
  auto* ge=r->GetBranch("RUN#PHGenIntegral");PHGenIntegral* g=nullptr;
  require(ge,path);ge->SetAddress(&g);
  require(ge->GetEntry(0)>0&&g&&g->get_N_Processed_Event()==1000,"exposure "+path);
  double lum=g->get_Integrated_Lumi();require(lum>0&&isfinite(lum)&&abs(g->get_CrossSection_Processed_Event()*lum-1000)<1.e-4,"bad lumi "+path);
  JetContainer* jets=nullptr;EventHeader* event=nullptr;
  auto* b=t->GetBranch("DST#ANTIKT#TRUTH#AntiKt_Truth_r04");auto* bh=t->GetBranch("DST#EventHeader");
  require(b&&bh,"missing branch "+path);
  b->SetAddress(&jets);bh->SetAddress(&event);t->SetCacheSize(1024*1024*2);t->AddBranchToCache(b,true);t->AddBranchToCache(bh,true);t->StopCacheLearningPhase();
  array<int,2000> hist{};double maxpt=0;int empty=0;
  for(int i=0;i<1000;++i){
   require(bh->GetEntry(i)>0&&event&&event->get_RunNumber()==29&&event->get_EvtSequence()==i+1,"wrong event "+path);
   require(b->GetEntry(i)>0&&jets,"jet input "+path);
   double lead=0;bool found=false;
   for(auto*j:*jets)if(j){
    double pt=j->get_pt();require(isfinite(pt)&&pt>=0,"bad jet "+path);
    double eta=j->get_eta();if(!(isfinite(eta)&&abs(eta)<=0.7)) continue;
    lead=max(lead,pt);found=true;
   }
   empty+=!found;
   // Empty jet lists are accounted for separately, and folded into bin 0
   // here only for the inclusive slice audit.
   require(lead<200,"outside technical axis "+path);
   ++hist.at(size_t(floor(10*lead)));maxpt=max(maxpt,lead);
  }
  out<<sample<<'\t'<<segment<<"\t1000\t"<<setprecision(17)<<lum<<'\t'<<g->get_CrossSection_Processed_Event()<<'\t'<<empty<<'\t'<<maxpt;
  for(size_t i=0;i<hist.size();++i)if(hist[i])out<<'\t'<<i<<':'<<hist[i];
  out<<'\n';++files;
  t->ResetBranchAddresses();r->ResetBranchAddresses();delete jets;delete event;delete g;
 }
 require(in.eof()&&files,"input incomplete");out.close();return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}