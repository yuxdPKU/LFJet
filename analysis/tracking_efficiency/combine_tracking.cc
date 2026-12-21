// Combine per-sample sufficient statistics, not per-sample efficiencies.
#include "pair_diagnostics.h"
#include <set>
namespace lftrack
{
using Values=std::array<double,10>;
void combine(const vector<Sample>& samples,const fs::path& inputs,const fs::path& out,
             const string& file,size_t keySize)
{
  vector<std::ifstream> in;
  std::ofstream dst(out/file);
  dst.exceptions(std::ios::failbit|std::ios::badbit);
  dst<<std::setprecision(17);
  string header;
  for(const auto &s:samples){
    in.emplace_back(inputs/s.name/file);
    string h;
    require(bool(std::getline(in.back(),h)) && h.find(fields)!=string::npos,"Invalid table header");
    if(header.empty()){header=h;dst<<h<<'\n';}
    require(h==header,"Different table formats");
  }
  size_t count=0;
  for(;;){
    Values raw{},weighted{};
    string label;
    int ended=0;
    for (size_t j=0;j<samples.size();++j){
      const auto &s=samples[j];
      lfmc::Fields r;
      if(!lfmc::read_record(in[j],r)){++ended;continue;}
      require(r.size()==keySize+raw.size() && r.front()==s.name,"Invalid sample row");
      string key;
      for(size_t i=1;i<keySize;++i)key+=","+r[i];
      if(label.empty()) label=key;
      require(label==key,"Mismatched bin in "+s.name);
      dst<<s.name<<key;
      Values x{};
      for(size_t i=0;i<raw.size();++i){
        long long n=std::stoll(r[keySize+i]);
        require(n>=0,"Negative raw count");
        x[i]=n;
        dst<<','<<n;
        if(s.nominal){
          raw[i]+=n;
          weighted[i]+=n*s.w*(i>=8?s.w:1.);
        }
      }
      require(x[0]==std::accumulate(x.begin()+1,x.begin()+8,0.) && x[8]==x[0] && x[9]==x[6],"Category count mismatch");
      dst<<'\n';
    }
    if(ended){require(ended==int(samples.size()),"Truncated tables");break;}
    dst<<"raw"<<label; for(double x:raw)dst<<','<<x;
    dst<<"\nweighted"<<label; for(double x:weighted)dst<<','<<x;
    dst<<'\n';++count;
  }
  require(count>0,"Empty sample tables");
  dst.close();
  std::cout<<file<<" "<<count<<" bins across "<<samples.size()<<" samples + raw and weighted estimates\n";
}
}

int main(int argc,char **argv)
try
{
  using namespace lftrack;
  if(argc!=5)throw std::runtime_error("combine_tracking TAG weights.csv PARTS DEST");
  const auto samples=read_weights(argv[2]);
  const fs::path inputs=argv[3],out=argv[4];
  std::set<string> names;
  for(const auto &s:samples){
    std::ifstream meta(inputs/s.name/"complete.txt");
    string tag,name;
    long long input,kept,n;
    require(bool(meta>>tag>>name>>input>>kept>>n) && tag==argv[1] && name==s.name &&
            input==s.input && kept==s.kept && n>0 && names.insert(name).second,"Incomplete scan "+s.name);
  }
  combine(samples,inputs,out,"diagnostics.csv",8);
  combine(samples,inputs,out,"pt_radius.csv",9);
  return 0;
}
catch(const std::exception &e){std::cerr<<"combine_tracking: "<<e.what()<<'\n';return 1;}
