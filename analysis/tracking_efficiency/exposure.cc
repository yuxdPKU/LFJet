// Count the actual generated exposure and retained leading-jet intervals before
// the central tables are published. All five independent scans are cross-checked
// against the final official weights and selection bins during combine.
#include <mc/manifest.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <iomanip>
#include <sstream>
#include <iostream>
#include <cmath>
#include <filesystem>
int main(int argc,char**argv)try{
 if(argc!=6)throw std::runtime_error("exposure DIR NAME EXPECTED_SEGMENTS LO HI");
 const auto path=std::filesystem::path(argv[1]);const std::string sample=argv[2];
 const int segments=std::stoi(argv[3]);
 const auto lo=std::stod(argv[4]),hi=std::stod(argv[5]);
 long long total=0,kept=0;
 for(int first=0;first<segments;first+=500){
  std::ostringstream filename;
  filename<<"matched_"<<std::setfill('0')<<std::setw(6)<<first<<"_"<<std::setw(6)<<first+499<<".root";
  TFile file((path/filename.str()).c_str(),"READ");
  if(file.IsZombie()||file.TestBit(TFile::kRecovered))throw std::runtime_error("bad input "+filename.str());
  auto text=[&](const char* key){auto obj=file.Get<TNamed>(key);if(!obj)throw std::runtime_error(key);return std::string(obj->GetTitle());};
  auto cut=file.Get<TParameter<double>>("lfmc_match_min_weight");
  if(!cut||cut->GetVal()!=15||text("lfmc_match_selection")!="eta11-leading-v1"||text("lfmc_match_sample")!=sample||text("lfmc_match_digest")!=lfmc::expected_code)throw std::runtime_error("bad match identity");
  TTreeReader r("match_events",&file); TTreeReaderValue<int> run(r,"run"),seg(r,"segment"),event(r,"event");TTreeReaderValue<double> lead(r,"lead_truth_pt");
  int i=0;
  while(r.Next()){
   if(*run!=28||*seg!=first+i/1000||*event!=1+i%1000||!std::isfinite(*lead))throw std::runtime_error("wrong event key/lead");
   kept+=(*lead>=lo&&*lead<hi);++total;++i;
  }
  if(i!=500000||r.GetEntryStatus()!=TTreeReader::kEntryBeyondEnd)throw std::runtime_error("partial block");
 }
 if(total!=1000LL*segments || kept==0)throw std::runtime_error("incomplete exposure");
 std::cout<<total<<' '<<kept<<'\n';
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
