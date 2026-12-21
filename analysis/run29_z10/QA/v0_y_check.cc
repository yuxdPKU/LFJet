#include "feed_down/origin.h"
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TFile.h>
#include <array>
#include <iostream>
#include <cmath>
#include <stdexcept>
#include <map>
#include <fstream>
using namespace std;

struct Compare {
  long n=0,eta=0,y=0,both=0;
  void add(bool e,bool r) {++n; eta+=e; y+=r; both+=e&&r;}
};
int main(int argc,char**argv) {
 if(argc!=4) return 2;
 double ymax=std::stod(argv[3]);
 TFile file(argv[1]); auto *t=file.Get<TTree>("truth_v0");
 auto *events=file.Get<TTree>("truth_jet");
 if(!t||!events||events->GetEntries()!=10000000)throw runtime_error("bad source");
 TTreeReader r(t);
 TTreeReaderValue<int> id(r,"g4_mother_id"),pid(r,"g4_mother_pdg"),par(r,"g4_parent_id"),ppid(r,"g4_parent_pdg"),pri(r,"g4_primary_id"),xi(r,"xi_origin"),run(r,"run"),seg(r,"segment");
 TTreeReaderValue<double> px(r,"g4_mother_px"),py(r,"g4_mother_py"),pz(r,"g4_mother_pz"),en(r,"g4_mother_e");
 TTreeReaderValue<bool> target(r,"g4_target_decay");
 double edges[]={0.5,0.8,1.1,1.4,1.8,2.2,3.,4.,5.};
 map<pair<int,int>,Compare> counts;
 long rows=0; int last=-1;
 while(r.Next()){
   ++rows;
   if(*run!=29||*seg<last||*seg>=10000||!*target)throw runtime_error("wrong run, segment or channel");
   last=*seg;
   lfmc::Mother m{};m.id=*id;m.pdg=*pid;m.parent_id=*par;m.parent_pdg=*ppid;m.primary_id=*pri;m.xi_origin=*xi;
   if(lfmc::origin(m)!="Primary")continue;
   double pt=hypot(*px,*py);
   if(!(pt>0.5&&pt<5))continue;
   if(!isfinite(*en)||!(*en>abs(*pz)))throw runtime_error("unphysical E or pz");
   bool e=abs(asinh(*pz/pt))<1.1,y=abs(atanh(*pz / *en))<=ymax;
   for(int i=0;i<8;i++)if(pt>edges[i]&&pt<edges[i+1]){counts[{*pid,i}].add(e,y);counts[{*pid,-1}].add(e,y);}
 }
 if(rows!=t->GetEntries()||!rows)throw runtime_error("truncated input");
 ofstream csv(argv[2]);
 csv<<"pdg,lo,hi,before,eta11,y05,both,eta_only,y_only\n";
 for(const auto& [key,c]:counts){
    auto [pdg,i]=key;
    double lo=i<0?.5:edges[i],hi=i<0?5:edges[i+1];
    csv<<pdg<<","<<lo<<","<<hi<<","<<c.n<<","<<c.eta<<","<<c.y<<","<<c.both<<","<<c.eta-c.both<<","<<c.y-c.both<<"\n";
 }
 cerr<<"run29 MB events="<<events->GetEntries()<<" V0="<<rows<<" last="<<last<<"\n";
}
