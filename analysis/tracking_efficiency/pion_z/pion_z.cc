// Joint check for the lowest V0 bin. The pair decision is the one verified
// against TrackTruthMatches in the formal tracking diagnostics.
#include "../pair_diagnostics.h"
#include <mc/manifest.h>
#include <TTree.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <iomanip>
namespace pion{
using namespace lftrack;
struct Tree{
 TTree*t;long long pos=0;
 Tree(TFile&f,const char*name):t(f.Get<TTree>(name)){
  require(t&&!f.IsZombie()&&!f.TestBit(TFile::kRecovered),name);
  t->SetBranchStatus("*",0);t->SetCacheSize(8*1024*1024);
 }
 template<typename X>void bind(const char*name,X*target){
  t->SetBranchStatus(name,1);
  require(t->SetBranchAddress(name,target)==TTree::kMatch,name);
  t->AddBranchToCache(name);
 }
 void next(){if(pos>=t->GetEntries()||t->GetEntry(pos++)<=0)throw std::runtime_error("bad entry");}
 void end(){require(pos==t->GetEntries(),"incomplete input");}
 ~Tree(){t->ResetBranchAddresses();}
};
string named(TFile&file,const char*name){auto v=file.Get<TNamed>(name);require(v,name);return v->GetTitle();}
struct Row{long long a=0,m=0;};
using Key=std::tuple<string,int,int>;
using Counts=std::map<Key,Row>;
string sample;
const string tag="final_20261215";
const vector<string> names{"Lambda","LambdaBar","Kshort"};
const vector<string> zones{"all","lt10","10to20","ge20"};
const vector<string> pions{"all","lt0.1","0.1to0.15","0.15to0.2","ge0.2"};
void run(const fs::path&base,const fs::path&dest,const Sample&s){
 auto merged=base/s.name/"merge"/tag, matches=base/s.name/"match"/(tag+"_eta11");
 TFile in((merged/"all_mctruth_28.root").c_str(),"READ");
 require(named(in,"LFJetSample")==s.name&&named(in,"LFJetCode")==lfmc::expected_code,"truth provenance");
 Tree truth(in,"truth_jet");
 int run,seg,ev;double z;bool has;
 truth.bind("run",&run);truth.bind("segment",&seg);truth.bind("event",&ev);truth.bind("truth_pv_z",&z);truth.bind("has_truth_pv",&has);
 Counts totals;long long kept=0;
 vector<fs::path> paths;for(auto&f:fs::directory_iterator(matches)){
   string n=f.path().filename();if(n.size()==26&&n.substr(0,8)=="matched_"&&n.substr(21)==".root")paths.push_back(f.path());
 }
 std::sort(paths.begin(),paths.end());
 for(auto&path:paths){
  TFile f(path.c_str(),"READ");auto *cut=f.Get<TParameter<double>>("lfmc_match_min_weight");
  require(named(f,"lfmc_match_sample")==s.name&&named(f,"lfmc_match_digest")==lfmc::expected_code&&named(f,"lfmc_match_selection")=="eta11-leading-v1"&&cut&&cut->GetVal()==nominal,"match provenance");
  int r1,s1,e1,r2,s2,e2;double lead;unsigned n;
  Tree a(f,"match_events"),b(f,"matched_v0");
  a.bind("run",&r1);a.bind("segment",&s1);a.bind("event",&e1);a.bind("lead_truth_pt",&lead);a.bind("n_matched_v0",&n);
  b.bind("run",&r2);b.bind("segment",&s2);b.bind("event",&e2);
  lfmc::MatchedV0 v;
#define B(k) b.bind(#k,&v.k)
  B(mother_id);B(pdg);B(primary_id);B(parent_id);B(parent_pdg);B(xi_origin);B(xi_root);
  B(covered);B(pair);B(px);B(py);B(pz);B(truth_region);
#undef B
#define D(k) b.bind(#k,v.k)
  D(daughter_pdg);D(daughter_px);D(daughter_py);D(daughter_pz);
#undef D
  for(long long i=0;i<a.t->GetEntries();++i){
   a.next();truth.next();
   if(!has||!std::isfinite(z)||run!=28||r1!=run||s1!=seg||e1!=ev||seg!=(truth.pos-1)/1000||ev!=1+(truth.pos-1)%1000)throw std::runtime_error("event/vertex mismatch");
   const bool take=lead>=s.lo&&lead<s.hi;kept+=take;
   for(unsigned j=0;j<n;++j){
    b.next();
    if(r2!=run||s2!=seg||e2!=ev)throw std::runtime_error("daughter mismatch");
    if(!take || v.truth_region!=lfmc::JC || lambda_ks_jet::v0_pt_bin(std::hypot(v.px,v.py))!=0)continue;
    const auto m=lfmc::unpack(v);
    if(lfmc::origin(m)!="Primary"||!lfmc::accepted(m,0))continue;
    require(v.covered,"missing links");
    const int pion=m.pdg<0?211:-211;
    const auto &d=m.d[m.d[0].pdg==pion?0:1];
    require(d.pdg==pion,"bad pion");
    double pt=std::hypot(d.px,d.py);
    const int p=pt<.10?1:pt<.15?2:pt<.20?3:4;
    const int g=std::abs(z)<10?1:std::abs(z)<20?2:3;
    for(int ip:{0,p})for(int iz:{0,g}){
      auto &r=totals[{lfmc::species(v.pdg),ip,iz}];r.a++;r.m+=v.pair;
    }
   }
  }
  b.end();std::cout<<s.name<<" "<<truth.pos<<" input, kept "<<kept<<std::endl;
 }
 truth.end();require(truth.pos==s.input&&kept==s.kept,"exposure mismatch");
 std::ofstream out(dest);out.exceptions(std::ios::badbit|std::ios::failbit);
 out<<"sample,species,pion,abs_z,A,M\n";
 for(auto&h:names)for(int ip=0;ip<5;++ip)for(int iz=0;iz<4;++iz){
  auto&r=totals[{h,ip,iz}];
  out<<s.name<<','<<h<<','<<pions[ip]<<','<<zones[iz]<<','<<r.a<<','<<r.m<<'\n';
 }
 out.close();
}
}
int main(int argc,char**argv)try{
 if(argc!=5)throw std::runtime_error("pion_z WEIGHTS SAMPLE INPUT DEST");
 for(auto&s:lftrack::read_weights(argv[1]))if(s.name==argv[2]){pion::run(argv[3],argv[4],s);return 0;}
 throw std::runtime_error("invalid sample");
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
