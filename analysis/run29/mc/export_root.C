#include "../include/lfjet_csv.h"
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <set>

// ROOT entry point, also linked into the compiled offline driver.
void export_root(const char *input_dir, const char *output)
{
  using namespace lfmc;
  namespace fs = std::filesystem;
  const fs::path source = fs::path(input_dir)/"bins.csv", path(output);
  if (fs::is_symlink(path) || fs::weakly_canonical(path)==fs::weakly_canonical(source))
    throw std::runtime_error("Unsafe output file");
  const Fields quantities=split_fields("T A Pair F Same R XiCharged XiNeutral Other Unknown acceptance "
                                      "tracking tracking_error selection efficiency same_efficiency "
                                      "xi_fraction correction neff_T neff_R",' ');
  Fields required=split_fields("sample fold species jet region bin low high",' ');
  required.insert(required.end(),quantities.begin(),quantities.end());
  using Group=std::array<std::string,5>;
  std::map<Group,std::map<int,std::vector<double>>> groups;
  std::map<int,double> limits;
  for (const auto &row : read_csv(source.string(),required))
  {
    const auto &sample=row.at("sample"), &fold=row.at("fold"), &species=row.at("species"),
               &jet=row.at("jet"), &region=row.at("region");
    if (sample.empty() || sample=="lfjet_metadata" ||
        sample.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos ||
        !(fold=="train" || fold=="test" || fold=="all") ||
        !(species=="Kshort" || species=="Lambda" || species=="LambdaBar") ||
        !(region=="Inclusive" ? jet=="all" :
          ((region=="JC" || region=="PC" || region=="PC+" || region=="PC-") &&
           (jet=="pt5_inf" || jet=="pt5_10" || jet=="pt10_inf"))))
      throw std::runtime_error("Invalid MC histogram group");
    const int b=as_int(row.at("bin"));
    const double lo=as_double(row.at("low")),hi=as_double(row.at("high"));
    auto &values=groups[{sample,fold,species,jet,region}];
    if (b<0 || b>100000 || values.count(b) || !std::isfinite(lo) || !std::isfinite(hi) || !(hi>lo))
      throw std::runtime_error("Duplicate or invalid V0 pT bin");
    if (std::abs(limits.emplace(b,lo).first->second-lo)>1.e-8 ||
        std::abs(limits.emplace(b+1,hi).first->second-hi)>1.e-8)
      throw std::runtime_error("Inconsistent V0 pT edges");
    for (const auto &key:quantities)
    {
      const auto x=as_double(row.at(key));
      if (std::isinf(x)) throw std::runtime_error("Infinite histogram value "+key);
      values[b].push_back(x);
    }
  }
  if (groups.empty()) throw std::runtime_error("Empty MC bin table");
  std::vector<double> edges;
  for (const auto &[i,x]:limits)
  {
    if (i!=int(edges.size()) || (!edges.empty() && x<=edges.back())) throw std::runtime_error("Invalid pT axis");
    edges.push_back(x);
  }

  TDirectory::TContext context;
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
  const auto draft=path.string()+".tmp."+std::to_string(getpid());
  try
  {
    TFile file(draft.c_str(),"RECREATE","LFJet Run 29 MC corrections",6);
    if (file.IsZombie()) throw std::runtime_error("Failed to open ROOT output");
    auto *meta=file.mkdir("lfjet_metadata");
    const Row notes{
      {"source",fs::absolute(source).string()},
      {"folder_order","sample/fold/species/jet/region"},
      {"axis","V0 transverse momentum in GeV. Bin index in ROOT starts at 1."},
      {"contents","Undefined or absent values are NaN."},
      {"uncertainties","tracking_error uses the Pair-A overlap. See sumw2 columns in bins.csv for counts."},
      {"population","Conditional on a complete recorded charged decay. Other and unknown origins are separate."},
      {"selection","Truth mother |production z|<=10 cm. Independent reco KFP |primary_vertex_z|<=10 cm. A/T acceptance, Pair/A tracking factor, F/Pair selection, F/T total. T before mother eta, A requires |etaV0|<1.1. No truth daughter eta cut. The correction targets A. F selection including BC0, MVTX, INTT and KFParticle."},
      {"preview","Only nominal/all factors enter data corrections."}};
    for (const auto &[key,value]:notes)
    {
      TNamed named(key.c_str(),value.c_str());
      if (!meta || meta->WriteTObject(&named,key.c_str())<=0) throw std::runtime_error("Metadata write failed");
    }
    const int nbins=int(edges.size())-1;
    for (const auto &[key,bins]:groups)
    {
      TDirectory *dir=&file;
      for (const auto &part:key)
      {
        auto *next=dir->GetDirectory(part.c_str());
        dir=next ? next : dir->mkdir(part.c_str());
        if (!dir) throw std::runtime_error("Cannot create ROOT directory "+part);
      }
      for (std::size_t col=0;col<quantities.size();++col)
      {
        const auto &name=quantities[col];
        TH1D h(name.c_str(),(name+";V^{0} p_{T} [GeV];"+name).c_str(),nbins,edges.data());
        h.SetDirectory(nullptr);
        h.SetStats(false);
        if (!h.GetSumw2N()) h.Sumw2();
        for (int b=0;b<nbins;++b) h.SetBinContent(b+1,bins.count(b)?bins.at(b).at(col):NAN);
        h.SetEntries(0);
        if (dir->WriteTObject(&h,name.c_str())<=0) throw std::runtime_error("Cannot write histogram "+name);
      }
    }
    file.Close();
    if (file.TestBit(TFile::kWriteError)) throw std::runtime_error("Error closing ROOT file");
    fs::rename(draft,path);
  }
  catch (...) {std::error_code ec; fs::remove(draft,ec); throw;}
  std::cout << "Wrote " << groups.size()*quantities.size() << " histograms to " << path << '\n';
}
