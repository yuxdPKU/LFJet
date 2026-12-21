// Combine independent event and companion scans. Run only after both complete.
#include "../pair_diagnostics.h"
#include <set>
#include <algorithm>
#include <cmath>
#include <tuple>
namespace diagnostic {
using namespace lftrack;
using std::map;
using lfmc::Row;
using std::array;
using Count=long long;
using Key=std::tuple<string,string,string,string,string>;
struct Partner{
  // [target empty/has links][no companion/companion empty/companion has links] and M
  array<double,7> x{};
  void add(const Partner& r,double weight=1.){
    for(int i=0;i<7;i++)x[i]+=weight*r.x[i];
  }
  double eligible()const{return x[1]+x[2]+x[4]+x[5];}
  double A()const{return eligible()+x[0]+x[3];}
  double empty()const{return x[0]+x[1]+x[2];}
};
string ratio(double v,double n){return n>0?lfmc::number(v/n):"";}
void show(const Key &key,const Partner& p,std::ostream& out){
 const auto &[sample,group,species,bin,other]=key;
 const auto &x=p.x;
 out<<sample<<','<<group<<','<<species<<','<<bin<<','<<other;
 for(double v:x)out<<','<<v;
 out<<','<<p.A()<<','<<p.empty()<<','<<p.eligible()<<','<<ratio(p.empty(),p.A())<<','
    <<ratio(x[2],x[1]+x[2])<<','<<ratio(x[5],x[4]+x[5])<<','
    <<ratio(x[4],x[1]+x[4])<<','<<ratio(x[5],x[2]+x[5])<<'\n';
}
void summarize(const fs::path& src,const fs::path& dest,const fs::path& snap){
  const auto samples=read_weights(snap/"tables/weights.csv");
  map<Key,Partner> all;
  map<string,Sample> source;
  for(const auto& s:samples){
    source.emplace(s.name,s);
    string name=s.name;
    const auto dir=src/("scan_accepted."+name);
    require(fs::is_regular_file(dir/"done"),"Not finished "+s.name);
    auto rows=lfmc::read_csv((dir/(name+"_accepted.csv")).string());
    for(const auto& r:rows){
      auto group=r.at("group"),h=r.at("species"),b=r.at("bin"),other=r.at("comparison");
      require(r.at("sample")==name,"Sample mismatch");
      Partner x;
      int k=0;
      for(const string col:{"empty_alone","empty_other_empty","empty_other_linked","linked_alone","linked_other_empty","linked_other_linked","M"})x.x[k++]=std::stoll(r.at(col));
      require(all.emplace(Key{name,group,h,b,other},x).second,"Duplicated group");
      if(s.nominal){
       all[Key{"raw",group,h,b,other}].add(x);
       all[Key{"weighted",group,h,b,other}].add(x,s.w);
      }
      // Specific case of exactly two eligible mothers per event. Each event counts twice.
      if(other=="exactly_two_accepted"&&group=="accepted"){
        require(x.x[2]==x.x[4] && std::fmod(x.x[1],2.)==0 && std::fmod(x.x[5],2.)==0,"Paired counters disagree");
      }
    }
  }
  auto agree=[](double a,double b){return std::abs(a-b)<1.e-9*std::max(1.,std::abs(b));};
  long checks=0;
  for(auto &r:lfmc::read_csv((snap/"tracking_efficiency/diagnostics/pair_summary.csv").string())){
    auto s=r.at("sample"),reg=r.at("region"),h=r.at("species"),b=r.at("bin"),jet=r.at("jet");
    if(!((reg=="JC"&&jet=="pt5_inf") || (reg=="Inclusive"&&jet=="all"&&b=="-1")))continue;
    for(const string comp:{"other_accepted","all_recorded"}){
      auto k=Key{s,reg=="JC"?"JC":"inclusive",h,b=="-1"?"all":b,comp};
      const auto &x=all.at(k);
      require(agree(x.A(),std::stod(r.at("A")))&&agree(x.empty(),std::stod(r.at("none")))&&agree(x.x[6],std::stod(r.at("M"))),"V2 reference mismatch");
      ++checks;
    }
  }
  require(checks==7*3*10*2,"Incomplete reference");
  std::cout<<"Verified rows A, none and M: "<<checks<<std::endl;
  std::ofstream out(dest/"companion_summary.csv");
  out.exceptions(std::ios::failbit|std::ios::badbit);
  out<<std::setprecision(17)<<"sample,group,species,bin,comparison,empty_alone,empty_other_empty,empty_other_linked,linked_alone,linked_other_empty,linked_other_linked,M,A,empty,with_other,empty_fraction,other_link_if_empty,other_link_if_linked,target_link_if_other_empty,target_link_if_other_linked\n";
  for (auto &[k,v]:all){
    show(k,v,out);
    const auto &[s,g,h,b,o]=k;
    if((h=="Lambda"&&g=="JC"&&b=="0"&&o=="other_accepted")||
        ((s=="raw"||s=="weighted")&&((g=="JC"&&b=="0")||(g=="accepted")||(g=="event_mod5"&&o=="other_accepted"))))show(k,v,std::cout);
  }
}
struct Event{
 Count n=0,e=0,m=0,z=0;
 void add(const Event& v){n+=v.n;e+=v.e;m+=v.m;z+=v.z;}
 double rate()const{return double(z)/m;}
 void show(std::ostream& out)const{
  out<<n<<','<<e<<','<<m<<','<<z<<','<<ratio(e,n)<<','<<ratio(z,m)<<'\n';
 }
};
struct Lag{
 long double xx=0,yy=0,xy=0,x=0,y=0,n=0;
 void add(double l,double r){n+=1;x+=l;y+=r;xx+=l*l;yy+=r*r;xy+=l*r;}
 double value()const{return (n*xy-x*y)/std::sqrt((n*xx-x*x)*(n*yy-y*y));}
};
void audit(const fs::path& src,const fs::path& dest,const fs::path& snap){
 const auto samples=read_weights(snap/"tables/weights.csv");
 std::ofstream out(dest/"event_periodicity.csv"),lag(dest/"segment_check.csv");
 for(auto *stream:{&out,&lag}){stream->exceptions(std::ios::failbit|std::ios::badbit);*stream<<std::setprecision(12);}
 out<<"sample,group,bin,events,no_link,multi,no_link_multi,f0,f0_multi\n";
 lag<<"sample,segment_pairs,lag1_r,segments_zero_positive,segments,min_multi_f0,max_multi_f0\n";
 map<std::tuple<string,string,string>,Event> table;
 for(const auto &s:samples){
  string name=s.name;
  const auto dir=src/("scan_events."+name);
  require(fs::is_regular_file(dir/"done"),"Unfinished "+name);
  Lag l;
  Count last=-2,zero=0,nseg=0;
  double prev=0,lo=1,hi=0;
  std::set<int> ids;
  auto add=[&](string g,string k,const Event& v){
   table[{name,g,k}].add(v);
   if(s.nominal)table[{"four_samples_unsliced",g,k}].add(v);
  };
  for(const auto &r:lfmc::read_csv((dir/(name+"_event_audit.csv")).string())){
   const auto &g=r.at("group");int k=std::stoi(r.at("index"));
   require(r.at("sample")==name,"Mismatched event sample");
   Event v{std::stoll(r.at("events")),std::stoll(r.at("no_link")),std::stoll(r.at("multi")),std::stoll(r.at("no_link_multi"))};
   if(g=="segment"){
    require(k>last,"Wrong ordering");
    if(v.m && k==last+1&&std::isfinite(prev))l.add(prev,v.rate());
    last=k;prev=v.rate();zero+=(v.n==v.e);nseg++;
    if(v.m){lo=std::min(lo,prev);hi=std::max(hi,prev);}
   } else if(g=="event_id"){
    ids.insert(k);
    if(k>=1&&k<=1000)add("event_range",k<=200?"1_200":"201_1000",v);
    if(k>=0&&k<=999)add("zero_based_test",k<200?"0_199":"200_999",v);
   } else add(g,r.at("index"),v);
  }
  require(!ids.empty(),"No events");std::cout<<name<<" event ID range "<<*ids.begin()<<".."<<*ids.rbegin()<<std::endl;
  require(*ids.begin()==1&&*ids.rbegin()==1000&&ids.size()==1000,"Unexpected event range");
  require(nseg*1000==s.input,"Exposure mismatch");
  lag<<name<<','<<l.n<<','<<l.value()<<','<<zero<<','<<nseg<<','<<lo<<','<<hi<<'\n';
  std::cout<<name<<" lag "<<l.value()<<" empty segments "<<zero<<" / "<<nseg<<'\n';
 }
 for(const auto &[k,v]:table){
  const auto &[s,g,b]=k;
  out<<s<<','<<g<<','<<b<<',';v.show(out);
  if(g=="event_range"||g=="all"||(s=="four_samples_unsliced"&&(g=="event_mod5"||g=="segment_mod5"||g=="zero_based_test"))){
    std::cout<<s<<','<<g<<','<<b<<',';v.show(std::cout);
  }
 }
}
}
int main(int argc,char**argv)try{
 if(argc!=4)throw std::runtime_error("summarize_events INPUT_DIR OUTPUT_DIR SNAPSHOT");
 diagnostic::audit(argv[1],argv[2],argv[3]);
 diagnostic::summarize(argv[1],argv[2],argv[3]);
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
