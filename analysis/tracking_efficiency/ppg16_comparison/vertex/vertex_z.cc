#include <TTree.h>
#include <TFile.h>
#include <TBranch.h>
#include <TNamed.h>
#include <TH1D.h>
#include <TError.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <set>
#include <cmath>
#include <stdexcept>
using namespace std;
void check(bool b,const string& m){if(!b)throw runtime_error(m);}
int main(int argc,char** argv)try{
 check(argc==3,"scan_z base sample");
 string name(argv[2]);
 string path=string(argv[1])+"/"+name+"/merge/final_20261215/all_mctruth_28.root";
 int n=name=="MB"?20000:10000;
 TFile f(path.c_str(),"READ");auto *t=f.Get<TTree>("truth_jet");auto *m=f.Get<TTree>("LFJetSegments");
 check(t&&m&&m->GetEntries()==n&&t->GetEntries()==n*1000LL,"entry count");
 check(f.Get<TNamed>("LFJetSample")->GetTitle()==name&&string(f.Get<TNamed>("LFJetCode")->GetTitle())=="6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e","provenance");
 int seg=0,run=0,ev=0;bool ok=false;double z=0;
 t->SetBranchStatus("*",0);t->SetCacheSize(32*1024*1024);
 auto bind=[&](const char *key,auto *val) {t->SetBranchStatus(key,1);check(t->SetBranchAddress(key,val)==TTree::kMatch,key);t->AddBranchToCache(key,true);};
 bind("run",&run);bind("segment",&seg);bind("event",&ev);bind("has_truth_pv",&ok);bind("truth_pv_z",&z);t->StopCacheLearningPhase();
 long long valid=0,sel=0,sel10=0;long double sum=0,sq=0;int e0=0;
 TH1D h(("h_z_"+name).c_str(),"Truth PV;z (cm);Events",400,-400,400);h.SetDirectory(nullptr);
 for(int i=0;i<n*1000;++i){
  check(t->GetEntry(i)>0&&run==28&&seg==i/1000,"event metadata");
  if(i%1000==0)e0=ev;
  check(ev==e0+i%1000,"event sequence");
  if(!ok)continue;
  check(isfinite(z),"bad PV");
  ++valid;sel+=abs(z)<20;sel10+=abs(z)<10;sum+=z;sq+=z*z;h.Fill(z);
 }
 ofstream fs(name+".z");fs.exceptions(ios::badbit|ios::failbit);
 fs<<setprecision(13)<<name<<" "<<n*1000<<" "<<valid<<" "<<sum/valid<<" "<<sqrt(sq/valid-pow(sum/valid,2))<<" "<<sel10<<" "<<sel<<" "<<h.GetBinContent(0)<<" "<<h.GetBinContent(401)<<endl;
 for(int i=0;i<=401;i++)fs<<i<<" "<<h.GetBinCenter(i)<<" "<<h.GetBinContent(i)<<"\n";
 fs.close();
 cout<<name<<" N="<<valid<<" mean="<<sum/valid<<" RMS="<<sqrt(sq/valid-pow(sum/valid,2))<<" z20="<<double(sel)/valid<<endl;
 return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
