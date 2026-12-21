// V2 event controls. For other: 0=no other daughters, 1=none of the others linked,
// 2=an independent daughter has a link. jet_entry tests tree presence only.
#include <include/lfjet_csv.h>
#include <filesystem>
#include <iostream>
#include <array>
#include <set>
#include <algorithm>
#include <numeric>
namespace fs=std::filesystem;
using namespace std;
using Vec=array<double,10>;
const vector<string> fields{"A","none","first_only","second_only","shared_only","weak","M","missing","sumw2_A","sumw2_M"};
void check(bool ok,const string &s){if(!ok)throw runtime_error(s);}
void add(Vec& x,const Vec& v,double w=1){
  for(int j=0;j<10;++j)x[j]+=v[j]*w*(j>=8?w:1.);
}
Vec read(const lfmc::Row&r){
  Vec v{};
  for(int j=0;j<10;++j)v[j]=stod(r.at(fields[j]));
  check(v[7]==0 && v[0]>=v[6],"invalid denominator");
  return v;
}
string quotient(double a,double b){return b>0?lfmc::number(a/b):"";}
int main(int argc,char**argv)
try{
  if(argc!=2)throw runtime_error("vertex_summary SNAPSHOT_ETA11");
  fs::path snap=argv[1],d=snap/"tracking_efficiency/diagnostics",o=d/"event_vertex";
  map<string,double> weights;
  for(const auto &r:lfmc::read_csv((snap/"tables/weights.csv").string()))
    if(r.at("fold")=="all")weights[r.at("sample")]=stod(r.at("weight_pb"));
  check(weights.size()==5,"missing weights");
  map<string,Vec> totals,profiles;
  for(const auto &[name,w]:weights){
    check(fs::exists(o/name/"complete.txt"),"unfinished "+name);
    for(const auto &r:lfmc::read_csv((o/name/"vertex_counts.csv").string())){
      check(r.at("sample")==name,"wrong sample");
      const auto v=read(r); const auto k=r.at("species")+","+r.at("region")+","+r.at("jet")+",";
      auto z=stoi(r.at("zlow_cm"));const auto other=r.at("other"),jetrow=r.at("jet_entry");
      for(string bin:{r.at("bin"),string("-1")}){
        auto base=k+bin+",";
        for(string group:{name,string("raw"),string("weighted")}){
          if(group!=name && name=="Jet8GeV")continue;
          const double factor=group=="weighted"?w:1.;
          string key=group+","+base;
          add(totals[group+","+k+bin],v,factor);
          auto fill=[&](const string& axis,const string& value){add(profiles[key+axis+","+value],v,factor);};
          fill("z5",to_string(z));
          const int az=z<0?-z-5:z;
          fill("abs_z10",to_string(min(50,(az/10)*10)));
          fill("other",other);fill("jet_entry",jetrow);
          fill("abs_z10_other_"+other,to_string(min(50,(az/10)*10)));
        }
      }
    }
  }
  int count=0;
  for(const auto &r:lfmc::read_csv((d/"pair_summary.csv").string())){
    if(r.at("jet")=="pt5_10"||r.at("region")=="PC")continue;
    const auto k=r.at("sample")+","+r.at("species")+","+r.at("region")+","+r.at("jet")+","+r.at("bin");
    const auto val=read(r),x=totals[k];
    for(int j=0;j<10;++j)check(abs(x[j]-val[j])<1.e-10*max(1.,val[j]),"Mismatch "+k+" "+fields[j]);
    ++count;
  }
  check(count==1323 && totals.size()==1323,"wrong number of acceptance bins");
  ofstream out(o/"vertex_summary.csv.tmp");out.exceptions(ios::failbit|ios::badbit);
  out<<setprecision(17)<<"sample,species,region,jet,bin,axis,group";
  for(auto &f:fields)out<<','<<f;
  out<<",none_fraction,efficiency,effective_A\n";
  for(auto &[k,v]:profiles){
    out<<k;
    for(auto x:v)out<<','<<x;
    out<<','<<quotient(v[1],v[0])<<','<<quotient(v[6],v[0])<<','<<quotient(v[0]*v[0],v[8])<<'\n';
  }
  out.close();
  fs::rename(o/"vertex_summary.csv.tmp",o/"vertex_summary.csv");
  cout<<"PASS "<<count<<" exclusive category and exposure checks, profiles "<<profiles.size()<<'\n';
  return 0;
}catch(exception& e){cerr<<e.what()<<'\n';return 1;}
