#include <array>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <vector>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
using namespace std;
using Real=long double;
void req(bool ok,const char *msg){if(!ok)throw runtime_error(msg);}
struct Segment {
 int count=0;
 Real lumi=0;
 array<int,321> b{}; // 0.1 GeV/c, with overflow from 32 GeV/c
 int yield(int first,int last) const{
  int n=0;
  for(int i=first;i<last;++i)n+=b.at(i);
  return n;
 }
};
struct Count {
 long long n=0;
 Real lumi=0,cs=0,err=0;
};
struct Sample {
 string name;
 vector<Segment> rows;
 Count estimate(int lo,int hi)const{
  Count q;
  for(const auto& r:rows){q.n+=r.yield(lo,hi);q.lumi+=r.lumi;}
  q.cs=q.n/q.lumi;
  Real sq=0;
  for(const auto& r:rows){Real u=r.yield(lo,hi)-q.cs*r.lumi;sq+=u*u;}
  q.err=sqrt(sq*rows.size()/(rows.size()-1))/q.lumi;
  return q;
 }
};
struct Region{int a,b,low,high;};
int main(int argc,char**argv)try{
 req(argc==4,"overlap manifest nper output");
 const int n=stoi(argv[2]);req(n>1,"n");
 array<Sample,4> v;
 v[0].name="MB";v[1].name="Jet10GeV";v[2].name="Jet12GeV";v[3].name="Jet20GeV";
 ifstream files(argv[1]);string p,s;
 while(getline(files,p)){
  ifstream f(p);req(f.good(),"block");string name;
  while(getline(f,s)){
   istringstream input(s);Segment r;double sig,maxpt;int missing,id;
   req(bool(input>>name>>id>>r.count>>r.lumi>>sig>>missing>>maxpt),"bad line");
   auto sample=find_if(v.begin(),v.end(),[&](const Sample&d){return d.name==name;});
   req(sample!=v.end()&&int(sample->rows.size())==id&&r.count==1000&&r.lumi>0,"order");
   int j,c,total=0;char sep;
   while(input>>j>>sep>>c){req(j>=0&&sep==':'&&c>0,"bin");total+=c;r.b[min(320,j)]+=c;}
   req(total==r.count,"input total");
   sample->rows.push_back(r);
  }
 }
 for(auto &s:v)req(int(s.rows.size())==n,"sample size");
 vector<Region> win={{1,0,70,100},{1,0,90,100},{1,0,100,105},{1,0,100,110},{1,0,110,120},{1,0,120,140},{1,0,100,140},{2,1,120,130},{2,1,130,140},{2,1,140,150},{2,1,140,210},{3,2,200,210},{3,2,210,220},{3,2,210,270},{3,2,210,320}};
 ofstream out(argv[3]);out.exceptions(ios::failbit|ios::badbit);
 out<<setprecision(14)<<"low,high,num_sample,den_sample,num_raw,den_raw,num_pb,den_pb,ratio,se_ratio\n";
 for(const auto& q:win){
  const Sample& left=v[q.a];const Sample& right=v[q.b];
  auto x=left.estimate(q.low,q.high), y=right.estimate(q.low,q.high);
  req(x.cs>0&&y.cs>0,"invalid cross section");
  Real ratio=x.cs/y.cs,err=ratio*hypot(x.err/x.cs,y.err/y.cs);
  out<<q.low/10.<<','<<q.high/10.<<','<<left.name<<','<<right.name<<','<<x.n<<','<<y.n<<','<<x.cs<<','<<y.cs<<','<<ratio<<','<<err<<'\n';
 }
 out.close();return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}