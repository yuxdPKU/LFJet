#include <TTree.h>
#include <TFile.h>
#include <TBranch.h>
#include <TError.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <ffaobjects/EventHeader.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <set>
#include <cmath>
#include <stdexcept>
#include <algorithm>
using namespace std;
void check(bool b,const string& msg){if(!b)throw runtime_error(msg);}
int main(int argc,char** argv)try{
 check(argc==3,"scan aligned_list.tsv vertices.csv");ifstream src(argv[1]); ofstream dest(argv[2]); dest.exceptions(ios::badbit|ios::failbit);
 gErrorIgnoreLevel=kError;
 string sample,fn,ref;int seg=0;dest<<"sample,segment,event,x,y,z\n"<<setprecision(17);
 while(src>>sample>>seg>>fn>>ref){
  TFile f(fn.c_str(),"READ"), control(ref.c_str(),"READ");
  auto *t=f.Get<TTree>("T"),*jet=control.Get<TTree>("truth_jet");
  check(t&&jet&&t->GetEntries()==1000&&jet->GetEntries()==1000,fn);
  PHG4TruthInfoContainer *truth=nullptr; EventHeader *head=nullptr;TBranch *tb=nullptr,*hb=nullptr;
  for(auto* obj:*t->GetListOfBranches()){
   auto *br=dynamic_cast<TBranch*>(obj);string k=br->GetName();
   if(k.find("G4TruthInfo")!=string::npos){br->SetAddress(&truth);tb=br;}
   if(k.find("EventHeader")!=string::npos){br->SetAddress(&head);hb=br;}
  }
  check(tb&&hb,fn);
  t->SetCacheSize(64*1024*1024); t->AddBranchToCache(tb,true); t->AddBranchToCache(hb,true);t->StopCacheLearningPhase();
  int run=0,ev=0,id=0;double z=0;bool ok=false;
  jet->SetBranchStatus("*",0);
  auto bind=[&](const char *key,auto *val){jet->SetBranchStatus(key,1);check(jet->SetBranchAddress(key,val)==TTree::kMatch,key);};
  bind("run",&run);bind("segment",&id);bind("event",&ev);bind("truth_pv_z",&z);bind("has_truth_pv",&ok);
  set<int> seen;
  int valid=0;double sx=0,sy=0,sz=0;
  for(int i=0;i<1000;i++){
   check(tb->GetEntry(i)>0&&hb->GetEntry(i)>0&&truth&&head&&jet->GetEntry(i)>0,fn);
   check(run==28&&id==seg&&ev==head->get_EvtSequence()&&seen.insert(ev).second,fn+" event");
   auto *v=truth->GetPrimaryVtx(truth->GetPrimaryVertexIndex());check(ok==(v!=nullptr),fn);
   if(!ok)continue;
   check(isfinite(v->get_x())&&isfinite(v->get_y())&&isfinite(z)&&abs(z-v->get_z())<1e-7,"vertex mismatch");
   dest<<sample<<','<<seg<<','<<ev<<','<<v->get_x()<<','<<v->get_y()<<','<<z<<'\n';
   sx+=v->get_x();sy+=v->get_y();sz+=z;++valid;
  }
  dest.flush();cout<<sample<<" "<<seg<<" valid "<<valid<<" means "<<sx/valid<<" "<<sy/valid<<" "<<sz/valid<<endl;
  t->ResetBranchAddresses();jet->ResetBranchAddresses();delete truth;delete head;
 }
 check(src.eof(),"invalid list");return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}
