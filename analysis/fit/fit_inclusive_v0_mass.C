#ifdef __CLING__
R__LOAD_LIBRARY(libRooFit)
#endif

#include "../include/mass_fit_results.h"

namespace
{
using namespace lambda_ks_jet;

constexpr const char *caller = "fit_inclusive_v0_mass";
using CategorySpectra = std::array<std::vector<MassSpectra>, silicon_categories.size()>;

bool fill_inclusive_spectra(const TString &pattern, const std::vector<int> &runs, bool is_ks,
                            bool like_sign, bool bc_zero_only, CategorySpectra &spectra)
{
  TChain tree("DecayTree");
  tree.SetCacheSize(8 * 1024 * 1024);
  if (!add_runs(tree, caller, pattern, runs)) return false;

  TTreeReader reader(&tree);
  TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
  const TString particle = is_ks ? "K_S0" : "Lambda0";
  TTreeReaderValue<float> eta(reader, particle + "_pseudorapidity");
  TTreeReaderValue<float> mass(reader, particle + "_mass"), pt(reader, particle + "_pT");
  TTreeReaderValue<unsigned int> mvtx1(reader, "track_1_MVTX_nHits"), mvtx2(reader, "track_2_MVTX_nHits");
  TTreeReaderValue<unsigned int> intt1(reader, "track_1_INTT_nHits"), intt2(reader, "track_2_INTT_nHits");
  std::unique_ptr<TTreeReaderValue<int>> bc1, bc2, pdg1, pdg2;
  if (bc_zero_only)
  {
    bc1 = std::make_unique<TTreeReaderValue<int>>(reader, "track_1_bunch_crossing");
    bc2 = std::make_unique<TTreeReaderValue<int>>(reader, "track_2_bunch_crossing");
  }
  if (!is_ks)
  {
    pdg1 = std::make_unique<TTreeReaderValue<int>>(reader, "track_1_PDG_ID");
    pdg2 = std::make_unique<TTreeReaderValue<int>>(reader, "track_2_PDG_ID");
  }

  Long64_t rows = 0;
  while (reader.Next())
  {
    ++rows;
    if (!pass_pv(*pvz)) continue;
    if (bc_zero_only && (**bc1 != 0 || **bc2 != 0)) continue;
    const auto category = classify_silicon(*mvtx1, *mvtx2, *intt1, *intt2);
    if (spectra[silicon_index(SiliconCategory::Inclusive)].empty() &&
        spectra[silicon_index(category)].empty()) continue;
    if (!std::isfinite(*mass) || !(std::abs(*eta)<v0_eta_acceptance)) continue;
    const auto species = is_ks ? Combined : identify_species(**pdg1, **pdg2);
    const MassCandidate candidate{*mass, *pt, species, category};
    for (const auto selection : {SiliconCategory::Inclusive, category})
    {
      auto &group = spectra[silicon_index(selection)];
      if (group.empty()) continue;
      group[Combined].fill(candidate, like_sign);
      if (species != Combined) group[species].fill(candidate, like_sign);
    }
  }
  if (rows != tree.GetEntries())
  {
    Error(caller, "Read only %lld of %lld candidates in %s", rows, tree.GetEntries(), pattern.Data());
    return false;
  }
  return true;
}

bool fit_inclusive_channel(const TString &dataset, const TString &folder, bool is_ks,
                           const std::vector<int> &requested, PtBinning binning,
                           int min_entries, bool bc_zero_only, const std::vector<SiliconCategory> &categories)
{
  const int channel = is_ks ? 0 : 2;
  const auto os = file_pattern(dataset, candidate_channels[channel]);
  const auto ls = file_pattern(dataset, candidate_channels[channel + 1]);
  const auto runs = available_runs(caller, {os}, requested);
  if (runs.empty()) return false;

  std::vector<int> ls_runs;
  for (const int run : runs)
  {
    const auto path = file_for_run(ls, run);
    if (!gSystem->AccessPathName(path, kReadPermission)) ls_runs.push_back(run);
    else Warning(caller, "Like-sign spectrum unavailable for run %d: %s", run, path.Data());
  }

  CategorySpectra spectra;
  for (auto selection : categories)
  {
    auto &category = spectra[silicon_index(selection)];
    const int n_species = is_ks ? 1 : 3;
    category.reserve(n_species);
    for (int i = 0; i < n_species; ++i)
      category.emplace_back(binning, is_ks, MassFitData::Binned);
  }
  if (!fill_inclusive_spectra(os, runs, is_ks, false, bc_zero_only, spectra)) return false;
  if (!ls_runs.empty() && !fill_inclusive_spectra(ls, ls_runs, is_ks, true, bc_zero_only, spectra)) return false;

  const auto &config = is_ks ? ks_mass_fit : lambda_mass_fit;
  gSystem->mkdir(folder, true);
  const TString path = folder + "/" + config.file_stem + "_fits.root";
  TFile output(path, "RECREATE");
  if (output.IsZombie()) return false;
  TNamed("fit_scope", "Inclusive V0; no V0-jet matching").Write();
  TNamed("pv_selection", kPVSelection).Write();
  TNamed("v0_selection", "abs(eta_V0)<1.1; abs(primary_vertex_z)<10").Write();
  TNamed("input_tree", "DecayTree").Write();
  TNamed("input_pattern", os.Data()).Write();
  TNamed("likesign_input_pattern", ls.Data()).Write();
  TNamed("input_runs", format_runs(runs).Data()).Write();
  TNamed("likesign_input_runs", format_runs(ls_runs).Data()).Write();
  TNamed("silicon_category", categories.size() == silicon_categories.size() ? "all" : silicon_name(categories.front())).Write();
  TParameter<int>("bc_zero_only", bc_zero_only).Write();
  TNamed("signal_model", mass_signal_model).Write();
  TNamed("fit_method", binned_mass_fit_method).Write();
  TNamed("signal_yield_range", mass_signal_yield_range).Write();

  const char *species_names[] = {"Combined", "Lambda", "LambdaBar"};
  for (auto category : categories)
  {
    const char *name = silicon_name(category);
    auto *group = output.mkdir(name);
    if (!group) return false;
    const TString dir = folder + "/" + config.file_stem + "/" + name;
    auto &samples = spectra[silicon_index(category)];
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
      auto *destination = is_ks ? group : group->mkdir(species_names[i]);
      const TString fit_dir = is_ks ? dir : dir + "/" + species_names[i];
      if (!destination || !write_mass_fits(*destination, samples[i], os.Data(), fit_dir, min_entries, config))
        return false;
    }
  }
  output.Close();
  if (output.TestBit(TFile::kWriteError))
  {
    Error(caller, "Could not finalize %s", path.Data());
    return false;
  }
  Info(caller, "Saved inclusive fits in %s", path.Data());
  return true;
}
}

void fit_inclusive_v0_mass(const char *input = lambda_ks_jet::default_dataset, const char *channel = "both",
                           const char *output_dir = nullptr, double pt_min = 0, double pt_max = 10,
                           int min_entries = 100, bool bc_zero_only = true, const char *run_list = nullptr,
                           const char *silicon_category = "all")
{
  using namespace lambda_ks_jet;
  const TString choice(channel);
  if (choice != "both" && choice != "Kshort" && choice != "Lambda0")
  {
    Error(caller, "channel must be both, Kshort, or Lambda0");
    return;
  }
  const TString silicon(silicon_category);
  std::vector<SiliconCategory> categories;
  for (auto category : silicon_categories)
    if (silicon == "all" || silicon == silicon_name(category)) categories.push_back(category);
  if (categories.empty())
  {
    Error(caller, "silicon_category must be all, inclusive, match, unmatch, or mix");
    return;
  }
  const auto bins = pt_binning(caller, pt_min, pt_max, min_entries);
  if (!bins.bins) return;
  const TString dataset = input_directory(input);
  const auto requested = read_run_list(caller, run_list, dataset);
  if (requested.empty()) return;
  TString folder = output_dir ? TString(output_dir) : analysis_directory(dataset, "fit") + "/inclusive";
  if (!output_dir && silicon != "all") folder += "/" + silicon;
  if ((choice == "both" || choice == "Kshort") &&
      !fit_inclusive_channel(dataset, folder, true, requested, bins, min_entries, bc_zero_only, categories)) return;
  if (choice == "both" || choice == "Lambda0")
    fit_inclusive_channel(dataset, folder, false, requested, bins, min_entries, bc_zero_only, categories);
}
