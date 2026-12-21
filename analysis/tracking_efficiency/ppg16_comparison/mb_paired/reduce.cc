// Aggregate *only* the same verified truth records in each arm.
// Separate rows report truth daughter acceptance and pre-acceptance silicon proxies.
#include "base.h"
namespace lftrack{
using U=unsigned;
constexpr U kPair=2,kAny=4,kMVTX=8,kBoth=16,kBC=32;
const vector<string> views{"inclusive","JC_MBslice","JC_no_slice","PPG_Overleaf","PPG_Invenio","PPG_Overleaf_prompt","PPG_Invenio_prompt","inclusive_MBslice"};
const vector<string> species{"Kshort","Lambda","LambdaBar","LambdaBoth","AllSpecies"};
const vector<string> windows{"all","absz_lt10","absz_lt20","absz_10to20","absz_ge20"};
struct Stats{
 long long t=0,a=0,pair=0,m=0,si=0,v=0,b=0,bc=0,va=0,ba=0,bca=0;
 void take(bool acc,U k){
  ++t;a+=acc;pair+=!!(k&kPair);m+=acc&&bool(k&kPair);si+=!!(k&kAny);v+=!!(k&kMVTX);b+=!!(k&kBoth);bc+=!!(k&kBC);
  va+=acc&&bool(k&kMVTX);ba+=acc&&bool(k&kBoth);bca+=acc&&bool(k&kBC);
 }
};
struct Cell{
 Stats old,newer;
 long long gain=0,loss=0,both=0,neither=0;
 void take(bool acc,U l,U r){
  old.take(acc,l);newer.take(acc,r);
  if(!acc)return;
  bool a=l&kPair,b=r&kPair;
  if(a&&b) ++both;else if(b)++gain;else if(a)++loss;else ++neither;
 }
};
Cell g[8][5][5][17]{};
void collect(U code,U a,U b){
 int h=code&3,z=(code>>2)&3;
 bool lf=code&16,pp=code&32,jc=code&64,slice=code&128,acc=code&256,prompt=code&512;
 int k=(code>>10)&7,kp=(code>>13)&15,c=(code>>17)&7;
 require(h<=2&&z<=2&&(lf||pp),"Bad class");
 auto add=[&](int sel,int bin){
  auto hist=[&](int sp,int win){
    g[sel][sp][win][bin].take(acc,a,b);
    g[sel][sp][win][16].take(acc,a,b);
  };
  auto inc=[&](int sp){hist(sp,0);if(z==0)hist(sp,1);if(z<2)hist(sp,2);if(z==1)hist(sp,3);if(z==2)hist(sp,4);};
  inc(h);if(h)inc(3);inc(4);
 };
 if(lf){add(0,k);if(jc)add(2,k);if(slice){add(7,k);if(jc)add(1,k);}}
 if(pp){add(3,kp);add(4,c);if(prompt){add(5,kp);add(6,c);}}
}
struct Record{
 int id=-1,kept=-1;
 long long nv=0,nl=0;
 string mark,input,identity,rows;
 bool next(std::istream& f){
   string line;
   if(!std::getline(f,line))return false;
   std::istringstream ss(line);string extra;
   require(bool(ss>>id>>mark>>input>>identity>>kept>>nv>>nl>>rows)&&!(ss>>extra),"Malformed record");
   if(rows=="-")rows.clear();
   require(id>=0&&id<10000&&kept>=0&&kept<=1000&&identity.size()==64&&mark.size()==64&&input.size()==64&&rows.size()%7==0&&nv>=0&&nl>=0,"Invalid record");return true;
 }
};
U readval(const string& s,size_t k){
 unsigned v=0;for(int i=0;i<7;++i){char c=s[k+i];require((c>='0'&&c<='9')||(c>='a'&&c<='f'),"Non-hex code");v=v*16+unsigned(c>='a'?c-'a'+10:c-'0');}return v;
}
string frac(long long num,long long den){return den?lfmc::number(double(num)/den):"";}
int work(string mode,fs::path root,fs::path dest){
 const bool baseline=mode=="baseline",full=mode=="full";
 require(full||baseline||mode=="partial","Expected baseline, partial or full");
 std::ifstream left(root/"old_records.tsv"),right(dest/"selected.tsv");
 require(left.good()&&(baseline||right.good()),"Missing source files");
 std::map<int,Record> old;
 Record r;
 while(r.next(left))require(old.emplace(r.id,r).second,"Duplicated old segment");
 require(left.eof()&&old.size()==10000,"Expected 10000 old segments");
 long long count=0,kept=0,targets=0;
 std::set<int> ids;
 auto use=[&](const Record&other){
  const auto &a=old.at(other.id);
  require(ids.insert(other.id).second&&a.kept==other.kept&&a.input==other.input&&a.identity==other.identity&&a.nv==other.nv&&a.rows.size()==other.rows.size(),"Truth identity/exposure mismatch");
  ++count;kept+=a.kept;targets+=a.nv;
  for(size_t k=0;k<a.rows.size();k+=7){
   U l=readval(a.rows,k),w=readval(other.rows,k);
   require((l>>8)==(w>>8),"Truth flag mismatch");
   collect(l>>8,l&255,w&255);
  }
 };
 if(baseline){ for(const auto& entry:old)use(entry.second); }
 else {while(r.next(right))use(r);require(right.eof(),"Read failure");}
 require(count>0&&((!baseline&&!full)?count<10000:count==10000),"Invalid segment count for mode");
 std::ofstream o(dest/"counts.csv"),p(dest/"paired.csv");
 for(auto*s:{&o,&p})s->exceptions(std::ios::badbit|std::ios::failbit);
 string key="region,species,pvz,bin,low,high,";
 o<<key<<"arm,T,A,Pair,M,anySi,MVTX,bothSi,bothSi_BC0,A_MVTX,A_bothSi,A_bothSi_BC0,A_over_T,M_over_A,M_over_T,Pair_over_T,anySi_over_T,MVTX_over_T,bothSi_over_T,A_bothSi_over_A,A_bothSi_BC0_over_A\n";
 p<<key<<"T,A,old_M,new_M,old_only,new_only,both,neither,old_M_over_A,new_M_over_A,old_bothSi_in_A,new_bothSi_in_A,old_bothSi_in_A_over_A,new_bothSi_in_A_over_A\n";
 for(int h=0;h<5;h++)for(int s=0;s<8;s++)for(int z=0;z<5;z++)for(int j=0;j<=16;j++){
  auto &e=s==3||s==5?bins:s==4||s==6?coarse:lf;
  if(j!=16&&int(e.size())<=j+1)continue;
  auto &cell=g[s][h][z][j];auto &a=cell.old;auto &b=cell.newer;
  require(a.t==b.t&&a.a==b.a&&a.a==cell.gain+cell.loss+cell.neither+cell.both&&a.m==cell.both+cell.loss&&b.m==cell.gain+cell.both,"Nonconserving comparison");
  auto tag=[&](std::ostream&out){
   out<<views[s]<<','<<species[h]<<','<<windows[z]<<','<<(j==16?-1:j)<<','<<(j==16?e.front():e[j])<<','<<(j==16?e.back():e[j+1])<<',';
  };
  auto print=[&](const Stats&t,const char *arm){
   require(t.a>=t.m && t.t>=t.a && t.pair>=t.m && t.pair>=t.si&&t.si>=t.v&&t.v>=t.b&&t.b>=t.bc&&t.m>=t.va&&t.va>=t.ba&&t.ba>=t.bca,"Counts inconsistent");
   tag(o);
   o<<arm<<','<<t.t<<','<<t.a<<','<<t.pair<<','<<t.m<<','<<t.si<<','<<t.v<<','<<t.b<<','<<t.bc<<','<<t.va<<','<<t.ba<<','<<t.bca;
   o<<','<<frac(t.a,t.t)<<','<<frac(t.m,t.a)<<','<<frac(t.m,t.t)<<','<<frac(t.pair,t.t)<<','<<frac(t.si,t.t)<<','<<frac(t.v,t.t)<<','<<frac(t.b,t.t)<<','<<frac(t.ba,t.a)<<','<<frac(t.bca,t.a)<<'\n';
  };
  print(a,"old");if(baseline)continue;print(b,"new");tag(p);
  p<<a.t<<','<<a.a<<','<<a.m<<','<<b.m<<','<<cell.loss<<','<<cell.gain<<','<<cell.both<<','<<cell.neither<<','<<frac(a.m,a.a)<<','<<frac(b.m,b.a)<<','<<a.ba<<','<<b.ba<<','<<frac(a.ba,a.a)<<','<<frac(b.ba,b.a)<<'\n';
 }
 o.close();p.close();if(baseline)fs::remove(dest/"paired.csv");
 std::cout<<"VERIFIED "<<mode<<" segments="<<count<<" events="<<count*1000<<" MB_slice="<<kept<<" G4_target="<<targets<<'\n';
 return 0;
}
}
int main(int argc,char**argv)try{
 if(argc!=4)throw std::runtime_error("reduce baseline|partial|full OUT DEST");
 return lftrack::work(argv[1],argv[2],argv[3]);
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
