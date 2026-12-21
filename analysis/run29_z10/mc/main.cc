#include "campaign.h"
#include "manifest.h"
#include <TROOT.h>
#include <iostream>
#include <set>

void export_root(const char *,const char *);
void plot_mc(const char *,const char *,const char *);
void fit_mass(const char *,const char *,const char *,double,bool);
void apply_mc(const char *,const char *,const char *,const char *,double,double,const char *,bool);
void plot_preliminary(const char*,const char*,const char*);

int main(int argc,char **argv)
{
  using namespace lfmc;
  try
  {
    if (argc<2 || string(argv[1])=="--help")
    {
      std::cout << "lfjet_mc manifest --out segments.tsv [--partial] [--check-sizes] [--root DIR | --pilot DIR]\n"
                << "lfjet_mc run --manifest segments.tsv --work DIR [--min-weight 15] [--daughter-pt 0] "
                << "[--chunk 50] [--merge-only | --shard I --shards N]\n"
                << "lfjet_mc match --sample SAMPLE [--snapshot TAG] [--source merged|segments] [--first N --count N --chunk 500] [--root DIR] [--min-weight 15]\n"
                << "lfjet_mc from-match [--snapshot TAG] --work DIR [--partial] [--root DIR] [--config FILE] [--daughter-pt 0] [--min-weight 15]\n"
                << "lfjet_mc export --input-dir DIR --output FILE.root\n"
                << "lfjet_mc plot --input-dir DIR --output-dir DIR [--jet-group pt5_inf]\n"
                << "lfjet_mc fit [--preliminary] --input mass.csv --factors factors.csv --output fit_closure.csv [--min-neff 100]\n"
                << "lfjet_mc apply [--preliminary] --ks-fits FILE --lambda-fits FILE --factors CSV --output CSV "
                << "--br-ks NUMBER --br-lambda NUMBER [--jet-group all]\n";
      return argc<2 ? 2 : 0;
    }
    const string action=argv[1];
    if (action=="match" || action=="from-match") return matching_main(argc,argv);
    if (action=="manifest") return manifest_main(argc-1,argv+1);
    if (action=="run")
    {
      // The executable path seeds the cache key and locates run29.tsv.
      argv[1]=argv[0];
      return run_main(argc-1,argv+1);
    }
    gROOT->SetBatch(true);
    Row options;
    bool preliminary=false;
    if (argc>2 && string(argv[2])=="--preliminary") {
      if (action!="fit" && action!="apply" && action!="figures") throw std::invalid_argument("--preliminary requires fit/apply/figures");
      preliminary=true;
    }
    const std::map<string,std::set<string>> allowed={
      {"figures",{"--input-dir","--output-dir"}},
      {"export",{"--input-dir","--output"}},
      {"plot",{"--input-dir","--output-dir","--jet-group"}},
      {"fit",{"--input","--factors","--output","--min-neff"}},
      {"apply",{"--ks-fits","--lambda-fits","--factors","--output","--br-ks","--br-lambda","--jet-group"}}};
    if (!allowed.count(action)) throw std::invalid_argument("Unknown subcommand "+action);
    for (int i=preliminary?3:2;i<argc;i+=2)
      if (i+1==argc || !allowed.at(action).count(argv[i]) || !options.emplace(argv[i],argv[i+1]).second)
        throw std::invalid_argument("Invalid or repeated option "+string(argv[i]));
    auto get=[&](const string &key) {
      if (!options.count(key) || options.at(key).empty()) throw std::invalid_argument("Missing "+key);
      return options.at(key).c_str();
    };
    const auto jet=options.count("--jet-group") ? get("--jet-group") : "pt5_inf";
    if (action=="figures") plot_preliminary(get("--input-dir"),get("--output-dir"),preliminary?"preview":"nominal");
    if (action=="export") export_root(get("--input-dir"),get("--output"));
    if (action=="plot") plot_mc(get("--input-dir"),get("--output-dir"),jet);
    if (action=="fit") fit_mass(get("--input"),get("--factors"),get("--output"),
                               options.count("--min-neff")?as_double(get("--min-neff")):100.,preliminary);
    if (action=="apply") apply_mc(get("--ks-fits"),get("--lambda-fits"),get("--factors"),get("--output"),
                                 as_double(get("--br-ks")),as_double(get("--br-lambda")),jet,preliminary);
    return 0;
  }
  catch (const std::exception &e)
  {
    std::cerr << "LFJet MC: " << e.what() << '\n';
    return 1;
  }
}
