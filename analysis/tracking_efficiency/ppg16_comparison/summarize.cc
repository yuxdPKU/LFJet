#include <include/lfjet_csv.h>
#include <iostream>
#include <set>
#include <tuple>
#include <array>
#include <algorithm>
#include <vector>
using namespace std;
using namespace lfmc;
using Key=tuple<string,string,int,string>;
namespace fs=std::filesystem;
void check(bool b,const string& m){if(!b)throw runtime_error(m);}
int main(int argc,char **argv)
try{
 if(argc!=4)throw runtime_error("summarize mb.csv table3.csv frozen_tables_dir");
 map<Key,Row> grid;
 for(const auto&r:read_csv(argv[1])){
  Key k{r.at("selection"),r.at("species"),as_int(r.at("bin")),r.at("pvz")};
  check(grid.emplace(k,r).second,"Duplicate comparison key");
 }
 const vector<string> fields{"D","pair_any_weight","M","anySi","MVTX","bothSi","MVTX_sameBC","bothSi_BC0","A","M_in_A"};
 for(const auto &[k,v]:grid){
  const auto &s=get<0>(k);const auto &h=get<1>(k);const auto b=get<2>(k);const auto &z=get<3>(k);
  for(const auto &f:fields){
   auto val=[&](const string&sp,const string&slot){return stoll(grid.at(Key{s,sp,b,slot}).at(f));};
   if(h=="LambdaBoth")check(val(h,z)==val("Lambda",z)+val("LambdaBar",z),"charge sum");
   if(z=="all")check(val(h,z)==val(h,"absz_lt20")+val(h,"absz_ge20"),"vertex sum");
  }
 }
 fs::path ref=argv[3];
 double w=0;for(auto &r:read_csv((ref/"weights.csv").string()))
  if(r.at("sample")=="MB"&&r.at("fold")=="all"){
   check(stoi(r.at("events"))==20000000 && stoi(r.at("kept"))==19985534,"MB exposure mismatch");
   w=stod(r.at("weight_pb"));
  }
 check(abs(w-2098.5)<1e-10,"MB event weight mismatch");
 int n=0;
 ofstream out("lfjet_validation.csv");out.exceptions(ios::failbit|ios::badbit);
 out<<"species,bin,low,high,T,M_before_acceptance,A,M_in_A,classification\n";
 for(auto &r:read_csv((ref/"bins.csv").string())){
  if(r.at("sample")!="MB"||r.at("fold")!="all"||r.at("region")!="Inclusive"||r.at("jet")!="all")continue;
  auto &u=grid.at(Key{"lfjet_mb_slice",r.at("species"),as_int(r.at("bin")),"all"});
  check(stod(u.at("low"))==stod(r.at("low"))&&stod(u.at("high"))==stod(r.at("high")),"Edge mismatch");
  out<<u.at("species")<<','<<u.at("bin")<<','<<u.at("low")<<','<<u.at("high");
  for(auto& [a,b]:map<string,string>{{"1T","D"},{"2Pair","M"},{"3A","A"},{"4M","M_in_A"}}){
    const auto raw=stoll(u.at(b));
    check(abs(stod(r.at(a.substr(1)))/w-raw)<1e-6,"V2 count mismatch: "+r.at("species")+" "+r.at("bin")+" "+a);
    out<<','<<raw;
  }
  out<<",matched\n";++n;
 }
 out.close();
 check(n==24,"Reference row count");
 cout<<"Validated "<<n<<" formal MB bins, four independent counts each, and all charge sums and z partitions\n";
 ofstream tab("table3_side_by_side.csv");tab.exceptions(ios::failbit|ios::badbit);
 tab<<"edition,bin,low,high,reference_column,reference_eff,reference_error,MB_species,pvz,D,pair_w15,anySi,MVTX,bothSi,pair_over_D,anySi_over_D,MVTX_over_D,bothSi_over_D\n";
 int nr=0;
 for(const auto &r:read_csv(argv[2])){
  string s=r.at("edition")=="Overleaf_20261019"?"section41_y1":"invenio_y1";
  for(string h:{"Kshort","Lambda","LambdaBar","LambdaBoth"})for(string z:{"all","absz_lt10","absz_lt20","absz_ge20"}){
    const auto &u=grid.at({s,h,as_int(r.at("bin")),z});
    check(stod(u.at("low"))==stod(r.at("low"))&&stod(u.at("high"))==stod(r.at("high")),"reference edge");
    const string col=h=="Kshort"?"Kshort":"Lambda";
    for(string f:{"edition","bin","low","high"})tab<<r.at(f)<<',';
    tab<<col<<','<<r.at(col)<<','<<r.at("error_"+col)<<','<<h<<','<<z;
    for(string f:{"D","M","anySi","MVTX","bothSi","pair_over_D","anySi_over_D","MVTX_over_D","bothSi_over_D"})tab<<','<<u.at(f);
    tab<<'\n';++nr;
  }
 }
 tab.close();
 check(nr==368,"incomplete comparison");
 cout<<"Validated "<<nr<<" comparisons (23 bins x 4 species labels x 4 vertex scopes)\n";
 return 0;
}catch(const exception &e){cerr<<e.what()<<'\n';return 1;}
