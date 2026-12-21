#include "plot_tracking_diagnostics.C"
#include <TROOT.h>
#include <iostream>

int main(int argc,char** argv)
try
{
  if(argc!=2)throw std::runtime_error("plot_tracking_batch OUTPUT");
  gROOT->SetBatch(true);
  namespace fs=std::filesystem;
  for(const auto &jet:{"pt5_inf","pt10_inf","all"})
    for(const auto &region:{"JC","PC+","PC-","PC","Inclusive"})
    {
      if ((std::string(region)=="Inclusive")!=(std::string(jet)=="all"))continue;
      const auto path=fs::path(argv[1])/"plots"/(std::string(region)+"_"+jet);
      plot_tracking_diagnostics(argv[1],region,jet,0);
      for (const auto &stem:{"pair_outcomes_raw","pair_outcomes_weighted","pair_counts_bin0","threshold_bin0",
                             "first_pt_bin0","second_pt_bin0","first_weight_bin0","second_weight_bin0","radius_bin0","pt_radius_bin0"})
        for(const auto &ext:{".pdf",".png"})
          if(fs::file_size(path/(std::string(stem)+ext))<1000)throw std::runtime_error("Empty output in "+path.string());
      std::cout<<"Verified "<<path<<std::endl;
    }
  return 0;
}
catch(const std::exception &e){std::cerr<<"plot_tracking_batch: "<<e.what()<<'\n';return 1;}
