#pragma once
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <map>
#include <cmath>
#include <string>
#include <filesystem>

namespace lfmc {
struct FoldExposure { long long n; double lumi; };
using Weights=std::map<std::pair<std::string,std::string>,FoldExposure>;

// Each complete segment contributes exactly once to all and to one fold.
// These rows live in the input configuration to keep the exposure immutable.
inline Weights load_exposure(const std::string& text){
  Weights r;
  std::istringstream lines(text);
  for(std::string l; std::getline(lines,l);){
    if(l.rfind("#fold ",0)!=0)continue;
    std::istringstream row(l.substr(6));
    std::string sample,fold,extra; FoldExposure x{};
    if(!(row>>sample>>fold>>x.n>>x.lumi) || row>>extra || x.n<=0 || x.n%1000 || !std::isfinite(x.lumi) || x.lumi<=0 ||
       !r.emplace(std::make_pair(sample,fold),x).second) throw std::runtime_error("Bad PHGenIntegral row "+l);
  }
  if(r.size()!=12)throw std::runtime_error("Need three exposure rows per Run 29 sample");
  for(auto s:{"MB","Jet10GeV","Jet12GeV","Jet20GeV"}){
    auto a=r.at({s,"all"}), b=r.at({s,"train"}), c=r.at({s,"test"});
    if(a.n!=b.n+c.n || std::abs((b.lumi+c.lumi)/a.lumi-1.)>1.e-11)
      throw std::runtime_error("Inconsistent exposure for "+std::string(s));
  }
  return r;
}
inline Weights file_exposure(const std::filesystem::path& cfg){
  std::ifstream in(cfg); std::ostringstream s;s<<in.rdbuf();return load_exposure(s.str());
}
}

