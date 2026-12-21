// Paired Jet20/segment 0 control. The single-sample rates are unweighted.
#include <mc/analysis.h>
#include <include/lfjet_csv.h>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <algorithm>
#include <array>
#include <iomanip>
#include <set>
#include <vector>
#include <sstream>
#include <map>
#include <cmath>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TFile.h>

namespace {
namespace fs=std::filesystem;
using std::string;
using std::map;
using std::vector;
using lfmc::Row;
void check(bool ok,const string& msg){if(!ok)throw std::runtime_error(msg);}
struct Track {
  double z,pt;
  int bc,mvtx,intt,tpc,tpot;
  bool si()const{return mvtx>0&&intt>0;}
};
struct E {
  double z; int nt,nd,nl,tpc,si,combined;
  map<unsigned,Track> tracks{};
  map<int,std::pair<int,int>> daughters{};
  lfmc::Event event{};
  int rows=0;
};
using Input =map<int,E>;
Input load(const fs::path& root,int max){
  Input a;
  for(auto& r:lfmc::read_csv((root/"events.csv").string())){
    const int ev=stoi(r.at("event"));
    if(ev>max)continue;
    E e{stod(r.at("truth_z")),stoi(r.at("ntracks")),stoi(r.at("ndaughters")),stoi(r.at("nlinks")),stoi(r.at("tpc_seeds")),stoi(r.at("si_seeds")),stoi(r.at("combined"))};
    check(a.emplace(ev,e).second,"duplicate event");
  }
  check(a.size()==size_t(max),"incomplete events");
  for(auto& r:lfmc::read_csv((root/"tracks.csv").string())){
    const int ev=stoi(r.at("event"));
    if(ev>max)continue;
    auto &e=a.at(ev);
    Track t{stod(r.at("z")),std::hypot(stod(r.at("px")),stod(r.at("py"))),stoi(r.at("bc")),stoi(r.at("nMVTX")),stoi(r.at("nINTT")),stoi(r.at("nTPC")),stoi(r.at("nTPOT"))};
    check(e.tracks.emplace(stoul(r.at("rid")),t).second,"duplicate track");
  }
  for(auto& r:lfmc::read_csv((root/"links.csv").string())){
    const int ev=stoi(r.at("event"));
    if(ev>max)continue;
    auto &e=a.at(ev);
    int tid=stoi(r.at("tid")),pid=stoi(r.at("pdg")),mid=stoi(r.at("mid"));
    const auto rid=stoll(r.at("rid"));
    const float w=stof(r.at("weight"));
    auto key=std::make_pair(mid,pid);
    const bool inserted=e.daughters.emplace(tid,key).second;
    check(e.daughters.at(tid)==key,"daughter remapped");
    auto& l=e.event.links[tid];
    ++e.rows;
    if(rid<0){check(rid==-1&&w==0&&inserted,"bad empty link");continue;}
    check(inserted||!l.empty(),"mixed empty and nonempty links");
    for(const auto &old:l)check(old.id!=rid,"duplicate link");
    const auto &tr=e.tracks.at(rid);
    l.push_back({unsigned(rid),w,tr.bc==0,tr.si()});
  }
  for(const auto& [ev,e]:a)check(e.nt==int(e.tracks.size())&&e.rows==e.nl&&e.nd==int(e.daughters.size()),"row count mismatch");
  return a;
}
void verify_root(const fs::path& dir,const Input& in){
 auto file_for=[&](const string& k){
    fs::path path;
    for(auto &q:fs::recursive_directory_iterator(dir/k)) if(q.path().extension()==".root"&&q.is_regular_file()){check(path.empty(),"Multiple ROOT files");path=q.path();}
    check(!path.empty(),"Missing ROOT file: "+k);
    return path;
  };
 TFile f(file_for("mc_track_match").c_str(),"READ");
 check(!f.IsZombie()&&!f.TestBit(TFile::kRecovered),"Incomplete replay ROOT");
 TTreeReader r("TrackTruthMatches",&f);
 TTreeReaderValue<int> ev(r,"event"),tid(r,"truth_track_id");
 TTreeReaderValue<unsigned> rid(r,"reco_track_id"),mv(r,"nMVTX"),it(r,"nINTT");
 TTreeReaderValue<short> bc(r,"bunch_crossing");TTreeReaderValue<float>w(r,"match_weight");TTreeReaderValue<bool>found(r,"has_reco_match");
 int rows=0,expected=0;for(auto &[id,e]:in)expected+=e.rows;
 std::set<std::tuple<int,int,unsigned>> unique;
 while(r.Next()){
  if(*ev>int(in.size())) continue;
  const auto &e=in.at(*ev), &ref=e;
  const auto& list=ref.event.links.at(*tid);
  check(unique.emplace(*ev,*tid,*rid).second,"duplicate ROOT link");
  if(*found){
   auto tr=ref.tracks.at(*rid);
   check(tr.mvtx==int(*mv)&&tr.intt==int(*it)&&tr.bc==*bc,"ROOT silicon or BC mismatch");
   check(std::any_of(list.begin(),list.end(),[&](auto& x){return x.id==*rid&&x.weight==*w;}),"ROOT link mismatch");
  }else check(list.empty(),"ROOT missing link");
  ++rows;
 }
 check(expected==rows&&r.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"incomplete ROOT link coverage");
 TFile tr(file_for("mctruth").c_str(),"READ");
 check(!tr.IsZombie()&&!tr.TestBit(TFile::kRecovered)&&tr.Get<TTree>("truth_jet")->GetEntries()==210,"truth events");
 std::cout<<"ROOT validation "<<dir.filename()<<" links "<<rows<<" events "<<in.size()<<std::endl;
}
struct Counts {
 int A=0,prod=0,old=0,now=0,oldsi=0,newsi=0,oldbc=0,newbc=0,none=0,gain=0,loss=0,both=0;
 void add(bool ref,int l,int r){
   ++A;prod+=ref;old+=l>0;now+=r>0;oldsi+=l>1;newsi+=r>1;oldbc+=l>2;newbc+=r>2;
   if(l&&r)++both;else if(l)++loss;else if(r)++gain;else ++none;
 }
};
int grade(const lfmc::Mother&m,const lfmc::Event& e){
 auto t=lfmc::track_pairs(m,e,15.0);
 check(t.covered,"daughter not covered");
 int r=0;
 for(const auto &[p,q]:t.pairs)r=std::max(r,p.silicon&&q.silicon?(p.bc0&&q.bc0?3:2):1);
 return r;
}
int band(double x){
 const double edges[]={0,5,10,15,20,25,30,40,50,60,80,100,120,150,200};
 return !std::isfinite(x)?-1:*std::prev(std::upper_bound(std::begin(edges),std::end(edges),std::abs(x)));
}
struct Summary {
 long n=0,empty=0,tpc=0,combined=0,tracks=0,bc0=0,si=0,sibc0=0,d=0,l=0,qual=0;
 void add(const E& e){
  ++n;empty+=e.nt==0;tpc+=e.tpc;combined+=e.combined;tracks+=e.nt;d+=e.nd;
  for(const auto &[rid,t]:e.tracks){bc0+=t.bc==0;si+=t.si();sibc0+=t.si()&&t.bc==0;}
  for(const auto &[tid,v]:e.event.links){l+=!v.empty();qual+=std::any_of(v.begin(),v.end(),[](const auto& x){return x.weight>15;});}
 }
};
}
int main(int argc,char**argv)
try{
 if(argc!=5 && argc!=6)throw std::runtime_error("compare_config input_segment arms_dir output_dir event_count");
 const fs::path src=argv[1],arms=argv[2],out=argv[3];const int n=std::stoi(argv[4]);
 check(n>0&&n<=1000,"bad prefix");
 auto prod=lfmc::read_segment(src.string(),0,1000);
 auto l=load(arms/"old",n),r=load(arms/"new",n);
 if(argc==6){verify_root(fs::path(argv[5])/"old",l);verify_root(fs::path(argv[5])/"new",r);}
 map<int,double> pv;
 TFile f((src/"mctruth/outputKFParticle_mctruth_00000028_00000_00000.root").c_str(),"READ");
 TTreeReader read("truth_jet",&f); TTreeReaderValue<Int_t> id(read,"event");TTreeReaderValue<Double_t> z(read,"truth_pv_z");
 while(read.Next())check(pv.emplace(*id,*z).second,"duplicate generated vertex");
 check(pv.size()==1000,"bad PV count");
 check(fs::create_directory(out),"output directory exists");
 std::ofstream m(out/"paired_mothers.csv"),events(out/"paired_events.csv"),c(out/"efficiency.csv"),h(out/"track_absz.csv"),s(out/"event_summary.csv");
 for(auto* a:{&m,&events,&c,&h,&s}){a->exceptions(std::ios::failbit|std::ios::badbit);*a<<std::setprecision(12);}
 m<<"event,mid,pdg,truth_z,pt,region,reference_pt,leading_truth_pt,stitch,td0,td1,grade_prod,grade_old,grade_new\n";
 events<<"event,truth_z,leading_truth_pt,reference_pt,ntruth,old_tpc,new_tpc,old_si,new_si,old_track,new_track,daughters\n";
 c<<"region,species,pv,A,prod_M,old_M,new_M,old_Si,new_Si,old_SiBC0,new_SiBC0,neither,gain,loss,both\n";
 h<<"arm,pv,z_lower_cm,tracks,si,bc0,si_bc0\n";
 s<<"arm,pv,events,empty,tpc,combined,tracks,bc0,si,si_bc0,ndaughters,linked,above15\n";
 map<string,Counts> cnt;
 map<string,Summary> summary;
 map<string,map<int,std::array<int,4>>> hist;
 for(int i=1;i<=n;i++){
  const auto &a=l.at(i),&b=r.at(i);const auto& orig=prod.at(i);
  check(a.daughters==b.daughters&&a.nd==int(orig.mothers.size())*2&&std::abs(a.z-b.z)<1e-8&&std::abs(a.z-pv.at(i))<1.e-7,"different truth inputs at "+std::to_string(i));
  auto jet=lfmc::reference(orig.truth_jets);double lead=0;
  for(const auto &j:orig.truth_jets)lead=std::max(lead,double(j.pt));
  const bool slice=lead>=21&&lead<32;
  const string cat=std::abs(a.z)<20?"central":"outer";
  for(const string &zone:{cat,string("all")}){
   for(const string which:{"old","new"}){
    const auto &rec=which=="old"?a:b;
    summary[which+","+zone].add(rec);
    for(const auto &[rid,t]:rec.tracks){
     auto &val=hist[which+","+zone][band(t.z)];++val[0];val[1]+=t.si();val[2]+=t.bc==0;val[3]+=t.si()&&t.bc==0;
    }
   }
  }
  const double jpt=jet?jet->pt:0;
  events<<i<<','<<a.z<<','<<lead<<','<<jpt<<','<<orig.mothers.size()<<','<<a.tpc<<','<<b.tpc<<','<<a.si<<','<<b.si<<','<<a.nt<<','<<b.nt<<','<<a.nd<<'\n';
  for(const auto &mom:orig.mothers){
   for(const auto &t:mom.d)check(a.daughters.at(t.id)==std::make_pair(mom.id,t.pdg),"misaligned mother");
   double pt=std::hypot(mom.px,mom.py),eta=lfmc::pseudorapidity(mom.px,mom.py,mom.pz);
   if(lfmc::origin(mom)!="Primary"||!lfmc::accepted(mom,0)||!lfmc::inclusive(pt,eta))continue;
   float dr=0;
   const bool jc=lfmc::cone(jet,eta,std::atan2(mom.py,mom.px),dr)==lfmc::JC;
   const auto ref=grade(mom,orig),old=grade(mom,a.event),now=grade(mom,b.event);
   m<<i<<','<<mom.id<<','<<mom.pdg<<','<<a.z<<','<<pt<<','<<(jc?"JC":"other")<<','<<jpt<<','<<lead<<','<<slice<<','<<mom.d[0].id<<','<<mom.d[1].id<<','<<ref<<','<<old<<','<<now<<'\n';
   vector<string> regions{"inclusive"};
   if(jc)regions.push_back("JC");
   if(slice){regions.push_back("inclusive_slice");if(jc)regions.push_back("JC_slice");}
   for(const auto& rg:regions)for(const auto& name:{lfmc::species(mom.pdg),string("all")})
    for(const auto& zbin:{cat,string("all")})cnt[rg+","+name+","+zbin].add(ref>0,old,now);
  }
 }
 for(const string rg:{"inclusive","JC","inclusive_slice","JC_slice"})for(const string name:{"Lambda","LambdaBar","Kshort","all"})
  for(const string zbin:{"central","outer","all"}){
   string k=rg+","+name+","+zbin;const auto &a=cnt[k];
   check(a.A==a.none+a.gain+a.loss+a.both&&a.now==a.gain+a.both&&a.old==a.loss+a.both,"category sum");
   c<<k<<','<<a.A<<','<<a.prod<<','<<a.old<<','<<a.now<<','<<a.oldsi<<','<<a.newsi<<','<<a.oldbc<<','<<a.newbc<<','<<a.none<<','<<a.gain<<','<<a.loss<<','<<a.both<<'\n';
 }
 for(const auto &[k,a]:summary){
   s<<k<<','<<a.n<<','<<a.empty<<','<<a.tpc<<','<<a.combined<<','<<a.tracks<<','<<a.bc0<<','<<a.si<<','<<a.sibc0<<','<<a.d<<','<<a.l<<','<<a.qual<<'\n';
   long total=0;
   for(int z:{-1,0,5,10,15,20,25,30,40,50,60,80,100,120,150,200}){
      const auto &x=hist[k][z];
      h<<k<<','<<z<<','<<x[0]<<','<<x[1]<<','<<x[2]<<','<<x[3]<<'\n';
      total+=x[0];
   }
   check(total==a.tracks,"track histogram mismatch");
 }
 for(auto *a:{&m,&events,&c,&h,&s})a->close();
 std::cout<<"PASS checked paired events and original truth records for "<<n<<" events\n";
 return 0;
}catch(const std::exception &e){std::cerr<<e.what()<<"\n";return 1;}

