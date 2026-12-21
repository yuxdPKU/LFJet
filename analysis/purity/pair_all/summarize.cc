// Condense independent MC samples. A row is one species, region and bin.
// Bin fractions use Wilson score intervals with the denominator's event effective size.
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <sstream>
#include <map>
#include <iomanip>
#include <string>
#include <tuple>
#include <vector>
#include <stdexcept>
#include <filesystem>
using namespace std;
namespace fs=std::filesystem;
constexpr unsigned NC=13;
const array<string,NC> cols={"T","A","M","S","K","K_in_A","all","matched","remaining","prompt","best","outside_truth","both_pt20"};
const vector<string> species={"Kshort","Lambda","LambdaBar"};
const vector<string> groups={"MB","Inclusive","JC5","Outside5","PCplus5","PCminus5","PC5","JC10","Outside10","PCplus10","PCminus10","PC10"};
const vector<string> samples={"MB","Jet10GeV","Jet12GeV","Jet20GeV"};
const array<double,9> edge={.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.};
const map<string,int> nrows={{"all",1},{"pt",8},{"eta",11},{"mass",200}};
struct Measure{string label;unsigned n,d;};
const vector<Measure> rates={{"acceptance",1,0},{"tracking",2,0},{"silicon",3,2},{"selection",4,2},{"after_silicon",4,3},{"total",4,0},{"purity",7,6},{"prompt_fraction",9,6},{"unique_fraction",10,6}};
void ck(bool b,string s){if(!b)throw runtime_error(s);}
vector<string> split(string line){
 vector<string> v;stringstream ss(line);string w;
 while(getline(ss,w,','))v.push_back(w);
 return v;
}
struct Bin {
 array<long long,NC>raw{};
 array<double,NC>y{},q{};
 void add(unsigned i,long long n,long long n2,double w){
  ck(n>=0&&n2>=n,"invalid moments");
  raw[i]+=n;y[i]+=w*n;q[i]+=w*w*n2;
 }
};
using Key=tuple<string,string,string,int>;
using Map=map<Key,Bin>;
void wilson(ostream&o,const Bin&b,const Measure &m){
 double a=b.y[m.n],d=b.y[m.d];
 if(d==0){o<<",,,,";return;}
 ck(a>=0 && a<=(1+1e-12)*d,"non-nested "+m.label);
 const double p=min(1.,a/d),n=d*d/b.q[m.d];
 const double center=(p*n+.5)/(n+1),half=sqrt(n*p*(1-p)+.25)/(n+1);
 o<<','<<p<<','<<max(0.,p-center+half)<<','<<max(0.,center+half-p)<<','<<n;
}
int main(int argc,char**argv)try{
 ck(argc==4,"Usage summarize INPUT_DIR WEIGHTS.csv OUTPUT_DIR");
 const fs::path src=argv[1],dest=argv[3];
 fs::create_directories(dest);
 ifstream weights(argv[2]);string line;getline(weights,line);
 map<string,double>w;
 while(getline(weights,line)){
  auto fields=split(line);if(fields.at(1)=="all"){
   ck(stoll(fields[2])==10000000,"exposure");
   w[fields[0]]=stod(fields.at(5));
  }
 }
 Map hist;
 for(const auto&sample:samples){
  ifstream in(src/(sample+".csv"));
  ck(bool(getline(in,line)),sample);
  auto head=split(line);
  for(unsigned i=0;i<NC;i++)ck(head.at(5+2*i)==cols[i]&&head.at(6+2*i)==cols[i]+"2","schema");
  map<Key,bool> seen;
  while(getline(in,line)){
   auto v=split(line);
   ck(v.size()==5+NC*2&&v.at(0)==sample,"invalid input");
   const auto &group=v[1], &type=v[2], &axis=v[3];
   int j=stoi(v[4]);ck(j>=0&&j<nrows.at(axis),"bin");
   ck(find(groups.begin(),groups.end(),group)!=groups.end(),"region");
   ck(find(species.begin(),species.end(),type)!=species.end(),"particle");
   Key k{group,type,axis,j};
   ck(!seen[k],"duplicate raw record");seen[k]=true;
   if(group=="MB")ck(sample=="MB","jet event in MB");
   auto &bin=hist[k];double norm=group=="MB"?1.:w.at(sample);
   for(unsigned i=0;i<NC;i++)bin.add(i,stoll(v[5+2*i]),stoll(v[6+2*i]),norm);
  }
  for(const auto&type:species)ck(seen[Key{"Inclusive",type,"all",0}],"incomplete");
 }
 ofstream o(dest/"efficiency_purity.csv"),m(dest/"mass.csv");
 for(auto *f:{&o,&m}){
  f->exceptions(ios::failbit|ios::badbit);*f<<setprecision(15)<<"region,species,axis,bin,low,high";
 }
 for(auto &c:cols)o<<","<<c<<"_raw,"<<c<<","<<c<<"_sumw2";
 for(const auto&r:rates)o<<","<<r.label<<","<<r.label<<"_minus,"<<r.label<<"_plus,"<<r.label<<"_neff";
 o<<"\n";m<<",all_raw,matched_raw,remaining_raw,all,all_error,matched,matched_error,remaining,remaining_error\n";
 for(auto &group:groups)for(auto&type:species){
  auto total=hist.at(Key{group,type,"all",0});
  for(const auto &[axis,length]:nrows){
   array<long long,NC> sum{};
   for(int j=0;j<length;j++){
    const auto &b=hist[Key{group,type,axis,j}];
    for(unsigned i=0;i<NC;i++)sum[i]+=b.raw[i];
    ck(b.raw[6]==b.raw[7]+b.raw[8]&&b.raw[7]>=b.raw[9],"partition");
    const double lo=type=="Kshort"?.40:1.09, delta=(type=="Kshort"?.20:.05)/length;
    auto &file=axis=="mass"?m:o;
    file<<group<<','<<type<<','<<axis<<','<<j<<',';
    if(axis=="mass")file<<lo+delta*j<<','<<lo+delta*(j+1);
    else if(axis=="pt")file<<edge[j]<<','<<edge[j+1];
    else if(axis=="eta")file<<(-11+2*j)/10.<<','<<(-9+2*j)/10.;
    else file<<".5,5";
    if(axis=="mass"){
     for(int i:{6,7,8})m<<','<<b.raw[i];
     for(int i:{6,7,8})m<<','<<b.y[i]<<','<<sqrt(b.q[i]);
    }else{
     for(unsigned i=0;i<NC;i++)o<<','<<b.raw[i]<<','<<b.y[i]<<','<<b.q[i];
     for(const auto&r:rates)wilson(o,b,r);
    }
    file<<'\n';
   }
   for(unsigned i=axis=="mass"?6:0;i<NC;i++)ck(sum[i]==total.raw[i],"inconsistent projections");
  }
  std::cout<<group<<" "<<type<<" "<<total.raw[6]<<" "<<total.raw[7]<<" "<<total.raw[8]<<" "<<total.y[7]/total.y[6]<<std::endl;
 }
 o.close();m.close();
}catch(const std::exception&e){cerr<<e.what()<<endl;return 2;}

