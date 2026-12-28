#include "analysis.h"
#include <iostream>

using namespace lfmc;
int main(int argc,char **argv) try {
  if (argc!=3) throw std::invalid_argument("usage: test_segment RESULT_DIR SEGMENT");
  const auto events=read_segment(argv[1],std::stoi(argv[2]),1000);
  Counts n;
  for(const auto& [id,ev]:events) analyze(n,ev,{0,10,-1,15,0});
  if(n["Q,input"]!=1000 || n["Q,kept"]==0) throw std::runtime_error("No MB input");
  std::cout<<"MB events "<<n["Q,input"]<<", kept "<<n["Q,kept"]<<"\n";
  for (const auto& label:{"Inclusive,all","JC,pt5_inf","OutsideJC,pt5_inf","PC+,pt5_inf","PC-,pt5_inf"}) {
    std::cout<<label;
    for(const auto& stage:{"T","A","M","K","F"}){
      long long pt=0,eta=0;
      for (const auto& name:{"Kshort","Lambda","LambdaBar"}) {
        for(int b=0;b<11;b++){
          const string k=string(name)+","+label+","+std::to_string(b)+","+stage;
          pt+=n["E,pt,"+k];eta+=n["E,eta,"+k];
          if(string(stage)=="T") eta+=n["E,pt,"+k]-n["E,pt,"+name+","+label+","+std::to_string(b)+",A"];
          if (string(label)!="OutsideJC,pt5_inf" && n["E,pt,"+k]!=n["B,"+k])
            throw std::runtime_error("Mismatch in pT counts "+k);
        }
      }
      if(pt!=eta)throw std::runtime_error("Mismatch in pT / signed eta counts");
      std::cout<<" "<<stage<<"="<<pt;
    }
    std::cout<<'\n';
  }
  return 0;
} catch (const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
