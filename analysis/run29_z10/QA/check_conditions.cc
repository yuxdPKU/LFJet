// Re-sum the independent per-segment counts by ACTS conditions and cross-check all weighted bins.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <set>
#include <string>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
using Row = array<double,9>;
using Key = tuple<string,string,string,string>;
using Seg = pair<string,int>;
using Cell = tuple<string,string,string,string,int>;
const vector<string> samples={"MB","Jet10GeV","Jet12GeV","Jet20GeV"};
const map<string,string> particles={{"310","Kshort"},{"3122","Lambda"},{"-3122","LambdaBar"}};
const map<string,string> variants={{"C92d6fe7ac802","old"},{"C3ba4d6e54d0e","transition"},{"C0d23ba7179cb","new"}};
void require(bool ok,const string &s){if(!ok)throw runtime_error(s);}
vector<string> fields(string line){istringstream t(line);vector<string>x;while(getline(t,line,','))x.push_back(line);return x;}
double rat(double n,double d){return d>0?n/d:NAN;}
int main(int argc, char**argv)try{
 require(argc==4,"Usage: conditions MAP CONFIG mode");
 const bool final=string(argv[3])=="final";
 ifstream info(argv[1]);string s,k,r,arm,l;
 map<Seg,string> cdb;
 map<string,double> weight;
 getline(info,l);
 int i,n;double lum;
 while(info>>s>>i>>k)require(cdb.emplace(Seg{s,i},variants.at(k)).second,"duplicate condition");
 require(cdb.size()==40000,"incomplete condition inventory");
 ifstream cfg(argv[2]);
 while(getline(cfg,l)){
  istringstream t(l);
  if((t>>r>>s>>arm>>n>>lum)&&r=="#fold"&&arm=="all"){
    require(n==10000000&&lum>0,"bad exposure");weight[s]=1./lum;
  }
 }
 require(weight.size()==4,"missing weights");
 map<Key,Row> sums,raw2;
 map<Key,double> t_m,t2,m2;
 map<Key,long> nseg;
 map<Seg,int> input;
 map<string,int> sampleExposure;
 const vector<string> vars={"T","A","M","S","K","F","R","R_z_feed_in","Xi"};
 int seen=0;
 for(const auto& name:samples){
  if(!final&&name=="Jet20GeV")continue;
  for(int u:{0,5000}){
   string path=name+"_"+to_string(u)+".csv";
   ifstream f(path);require(bool(f),path);
   getline(f,l);require(l=="sample,segment,input,stitched,pdg,region,T,A,M,S,K,F,R,R_z_feed_in,Xi",l);
   int count=0;
   while(getline(f,l)){
    auto v=fields(l);require(v.size()==15&&v[0]==name&&v[2]=="1000",l);
    int j=stoi(v[1]);const auto&group=cdb.at({name,j});
    require(j==u+count/15,"wrong segment");++count;
    if(v[4]=="310"&&v[5]=="Inclusive"){
      require(input.emplace(Seg{name,j},stoi(v[3])).second,"duplicate exposure");
      sampleExposure[name]+=stoi(v[3]);++seen;
    }
    Row row{};
    for(int h=0;h<9;h++)row[h]=stod(v[h+6]);
    auto add=[&](const string &sample,const string &g,double w){
       Key key{sample,g,particles.at(v[4]),v[5]};
       auto&sum=sums[key];auto&second=raw2[key];
       ++nseg[key];
       for(int h=0;h<9;h++){sum[h]+=row[h]*w;second[h]+=row[h]*w*w;}
       t2[key]+=pow(row[0]*w,2);t_m[key]+=row[0]*row[5]*w*w;m2[key]+=pow(row[5]*w,2);
    };
    add(name,group,1);add(name,"all",1);if(final)add("nominal","all",weight.at(name));
   }
   require(count==75000,"short file");
  }
 }
 require(seen==(final?40000:30000),"source events");
 for(auto &[which,nn]:sampleExposure)cout<<which<<" kept "<<nn<<endl;
 ofstream out(final?"by_condition.csv":"first_three.csv");
 out<<setprecision(16)<<"sample,configuration,species,region,nsegments,T,A,M,S,K,F,R,R_z_feed_in,Xi,acceptance,tracking,silicon_per_pair,selection,inside_efficiency,efficiency,neff_T,neff_F,segment_se_F_over_T\n";
 for(auto&[key,sum]:sums){
   auto [p,c,h,reg]=key;
   auto [T,A,M,S,K,F,R,feed,Xi]=sum;
   double e=rat(F,T);
   double se=(T>0 && nseg[key]>1&&p!="nominal")?sqrt(max(0.,m2[key]-2*e*t_m[key]+e*e*t2[key])*nseg[key]/(nseg[key]-1))/T:NAN;
   out<<p<<','<<c<<','<<h<<','<<reg<<','<<nseg[key];
   for(double x:sum)out<<','<<x;
   for(double x:{rat(A,T),rat(M,A),rat(S,M),rat(K,M),rat(K,T),e,rat(T*T,raw2[key][0]),rat(F*F,raw2[key][5]),se})out<<','<<x;
   out<<'\n';
 }
 out.close();
 if(!final)return 0;
 ifstream bins("../tables/bins.csv");require(bool(bins),"no final bins");
 getline(bins,l);auto cols=fields(l);map<string,int> col;
 for(int z=0;z<int(cols.size());z++)col[cols[z]]=z;
 map<Key,Row> ref;
 while(getline(bins,l)){
   auto v=fields(l);
   auto val=[&](string z){return v.at(col.at(z));};
   if(val("fold")!="all")continue;
   auto reg=val("region"),jet=val("jet"),sample=val("sample");
   if(reg=="Inclusive"&&jet=="all")reg="Inclusive";
   else if(reg=="JC"&&jet=="pt5_inf")reg="JC5";
   else if(reg=="JC"&&jet=="pt10_inf")reg="JC10";
   else if((reg=="PC+"||reg=="PC-")&&jet=="pt5_inf")reg=(reg=="PC+"?"PCplus5":"PCminus5");
   else continue;
   Row &m=ref[Key{sample,"all",val("species"),reg}];
   for(int h=0;h<9;++h)if(h!=3){
    double x=h==8?stod(val("XiCharged"))+stod(val("XiNeutral")):stod(val(vars[h]));
    m[h]+=sample=="nominal"?x:x/weight.at(sample);
   }
 }
 require(ref.size()==75,"bin groups");
 int verified=0;
 for(const auto&[key,b]:ref){
   auto &sum=sums.at(key);
   for(int z=0;z<9;z++)if(z!=3){
     if(!(abs(sum[z]-b[z])<=1e-9*max(1.,abs(b[z])))){
       auto [q,g,h,rr]=key;
       cerr<<"mismatch "<<q<<" "<<h<<" "<<rr<<" "<<vars[z]<<" "<<sum[z]<<" "<<b[z]<<endl;
       return 3;
     }
     ++verified;
   }
 }
 cout<<"verified "<<verified<<" integrated sums against final output"<<endl;
 return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 2;}
