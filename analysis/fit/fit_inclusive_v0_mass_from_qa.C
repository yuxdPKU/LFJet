#ifdef __CLING__
R__LOAD_LIBRARY(libRooFit)
#endif

#include "../include/mass_fit_results.h"
#include <stdexcept>

namespace
{
using namespace lambda_ks_jet;
constexpr const char *caller = "fit_inclusive_v0_mass_from_qa";

void copy_complete_mass_bins(const TH1D &source, TH1D &target)
{
  constexpr double epsilon = 1.e-9;
  const auto &axis = *source.GetXaxis();
  const double min = target.GetXaxis()->GetXmin(), max = target.GetXaxis()->GetXmax();
  if (axis.GetXbins()->GetSize() != 0 || axis.GetXmin() > min + epsilon || axis.GetXmax() < max - epsilon)
    throw std::runtime_error("Incompatible mass axis for " + std::string(source.GetName()));

  int first = 1, last = axis.GetNbins();
  while (first <= last && axis.GetBinLowEdge(first) < min - epsilon) ++first;
  while (last >= first && axis.GetBinUpEdge(last) > max + epsilon) --last;
  if (first > last) throw std::runtime_error("No complete mass bins in " + std::string(source.GetName()));

  target.SetBins(last - first + 1, axis.GetBinLowEdge(first), axis.GetBinUpEdge(last));
  for (int bin = first; bin <= last; ++bin)
  {
    const int dest = bin - first + 1;
    target.SetBinContent(dest, source.GetBinContent(bin));
    target.SetBinError(dest, source.GetBinError(bin));
  }
  double error = 0;
  target.SetBinContent(0, source.IntegralAndError(0, first - 1, error));
  target.SetBinError(0, error);
  const int overflow = target.GetNbinsX() + 1;
  target.SetBinContent(overflow, source.IntegralAndError(last + 1, source.GetNbinsX() + 1, error));
  target.SetBinError(overflow, error);
  target.SetEntries(source.GetEntries());
}

void import_mass_spectrum(TFile &qa, const char *particle, const TString &pt_bin, MassSpectra::OsLs &spectra)
{
  const TString base = TString(particle) + "_mass_match";
  const TString os = base + pt_bin;
  const TString ls = base + "_ls" + pt_bin;
  const auto *opposite_sign = qa.Get<TH1D>(os);
  const auto *like_sign = qa.Get<TH1D>(ls);
  if (!opposite_sign || !like_sign)
    throw std::runtime_error("Missing " + std::string(os.Data()) + " or " + ls.Data() + " in " + qa.GetName());
  copy_complete_mass_bins(*opposite_sign, spectra.opposite_sign);
  copy_complete_mass_bins(*like_sign, spectra.like_sign);
}

void fit_qa_channel(const TString &dataset, const TString &qa_base, const TString &out_base,
                    PtBinning binning, int min_entries, bool is_ks)
{
  const auto &config = is_ks ? ks_mass_fit : lambda_mass_fit;
  const TString input = qa_base + "/" + config.file_stem + "/" + config.file_stem + "_histograms.root";
  TFile qa(input, "READ");
  const auto *run_list = qa.Get<TNamed>("input_runs");
  const auto *qa_dataset = qa.Get<TNamed>("input_directory");
  const auto *pv = qa.Get<TNamed>("pv_selection");
  if (!pv || TString(pv->GetTitle()) != kPVSelection)
    throw std::runtime_error("Rebuild V0 QA with " + std::string(kPVSelection));
  const auto *cut = qa.Get<TNamed>("v0_selection");
  if (!cut || !TString(cut->GetTitle()).Contains("abs(eta_V0)<1.1")) throw std::runtime_error("Use QA with V0 eta cut");
  if (qa.IsZombie() || qa.TestBit(TFile::kRecovered) || !run_list || !qa_dataset ||
      input_directory(qa_dataset->GetTitle()) != dataset)
    throw std::runtime_error("Invalid QA input or dataset mismatch in " + std::string(input.Data()));

  const char *particles[] = {"Lambda0", "Lambda", "LambdaBar"};
  const char *species_names[] = {"Combined", "Lambda", "LambdaBar"};
  const int species_count = is_ks ? 1 : 3;
  std::vector<MassSpectra> spectra;
  spectra.reserve(species_count);
  for (int i = 0; i < species_count; ++i)
  {
    auto &sample = spectra.emplace_back(binning, is_ks, MassFitData::Binned);
    const char *particle = is_ks ? "K_S0" : particles[i];
    import_mass_spectrum(qa, particle, "", sample.integrated);
    for (int bin = 0; bin < binning.bins; ++bin)
      import_mass_spectrum(qa, particle, TString::Format("_bin%d", binning.first + bin), sample.bins[bin]);
  }

  gSystem->mkdir(out_base, true);
  const TString path = out_base + "/" + config.file_stem + "_fits.root";
  TFile output(path, "RECREATE");
  if (output.IsZombie()) throw std::runtime_error("Could not write " + std::string(path.Data()));
  TNamed("fit_scope", "Inclusive V0; no V0-jet matching").Write();
  TNamed("mass_spectrum_source", input.Data()).Write();
  TNamed("pv_selection", kPVSelection).Write();
  TNamed("v0_selection", "abs(eta_V0)<1.1; abs(primary_vertex_z)<10").Write();
  TNamed("input_runs", run_list->GetTitle()).Write();
  TNamed("likesign_input_runs", run_list->GetTitle()).Write();
  TNamed("silicon_category", "match").Write();
  TParameter<int>("bc_zero_only", 1).Write();
  TNamed("signal_model", mass_signal_model).Write();
  TNamed("fit_method", binned_mass_fit_method).Write();
  TNamed("signal_yield_range", mass_signal_yield_range).Write();
  auto *match = output.mkdir("match");
  if (!match) throw std::runtime_error("Could not create match fit directory");
  const TString folder = out_base + "/" + config.file_stem;
  for (int i = 0; i < species_count; ++i)
  {
    auto *group = is_ks ? match : match->mkdir(species_names[i]);
    const TString dir = is_ks ? folder : folder + "/" + species_names[i];
    const mass_plot::Selection cuts{"match", is_ks ? "ks" : species_names[i], true};
    if (!group || !write_mass_fits(*group, spectra[i], input.Data(), dir, min_entries, config, cuts))
      throw std::runtime_error("Could not save fits in " + std::string(dir.Data()));
  }
  output.Close();
  if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Could not finalize " + std::string(path.Data()));
  Info(caller, "Saved %s", path.Data());
}
}

void fit_inclusive_v0_mass_from_qa(const char *input = lambda_ks_jet::default_dataset, const char *channel = "both",
                                   const char *qa_dir = nullptr, const char *output_dir = nullptr,
                                   double pt_min = 0, double pt_max = 10, int min_entries = 100)
{
  using namespace lambda_ks_jet;
  lfplot::init();
  const TString choice(channel);
  if (choice != "both" && choice != "Kshort" && choice != "Lambda0")
  {
    Error(caller, "channel must be both, Kshort, or Lambda0");
    return;
  }
  const auto binning = pt_binning(caller, pt_min, pt_max, min_entries);
  if (!binning.bins) return;
  const auto dataset = input_directory(input);
  const TString qa_base = qa_dir ? TString(qa_dir) : analysis_directory(dataset, "QA");
  const TString folder = output_dir ? TString(output_dir) : analysis_directory(dataset, "fit") + "/inclusive/from_qa";
  try
  {
    if (choice == "both" || choice == "Kshort") fit_qa_channel(dataset, qa_base, folder, binning, min_entries, true);
    if (choice == "both" || choice == "Lambda0") fit_qa_channel(dataset, qa_base, folder, binning, min_entries, false);
  }
  catch (const std::exception &error)
  {
    Error(caller, "%s", error.what());
  }
}
