#include "../include/jet_mass_spectra.h"

#include <TCanvas.h>
#include <TLatex.h>
#include <TPad.h>
#include <TStyle.h>

#include <array>
#include <memory>
#include <stdexcept>
#include <unordered_map>

namespace
{
using namespace lambda_ks_jet;

constexpr double cone_radius = 0.4;

struct MatchedChannel
{
  const char *caller, *particle, *output_name;
  int tree_index;
  double mass_min, mass_max;

  bool split_species() const { return tree_index == 2; }
};

constexpr MatchedChannel kshort_channel{"plot_kshort_matched_jet", "K_S0", "kshort_matched_jet", 0, 0.475, 0.512};
constexpr MatchedChannel lambda_channel{"plot_lambda_matched_jet", "Lambda0", "lambda_matched_jet", 2, 1.110, 1.122};
constexpr const char *lambda_species[] = {"Combined", "Lambda", "LambdaBar"};
constexpr const char *lambda_labels[] = {"#Lambda + #bar{#Lambda}", "#Lambda", "#bar{#Lambda}"};

struct JetObservable
{
  const char *branch;
  const char *axis;
  int bins;
  double low, high;
};

enum JetColumn { JetEnergy = 0, JetEta = 3, JetPhi, JetCalibratedPt };

const std::array<JetObservable, 9> jet_observables{{
    {"e", "E [GeV]", 220, -20, 200},
    {"et", "E_{T} [GeV]", 170, -20, 150},
    {"pt", "p_{T} [GeV/c]", 150, 0, 150},
    {"eta", "#eta", 120, -1.5, 1.5},
    {"phi", "#phi [rad]", 128, -TMath::Pi(), TMath::Pi()},
    {"pt_calib", "Calibrated p_{T} [GeV/c]", 200, 0, 200},
    {"emcal_frac", "EMCal energy fraction", 150, -1, 2},
    {"ihcal_frac", "IHCal energy fraction", 150, -1, 2},
    {"ohcal_frac", "OHCal energy fraction", 150, -1, 2}
}};

enum VertexPlot { RecoZ, ValidZ, ValidFraction, SVTXMBDCount, SVTXOnlyCount, MBDOnlyCount, VertexCategory };

struct SelectedJetQA
{
  std::array<TH1D, jet_observables.size()> jets;
  TH1D njet;
  std::array<TH1D, 7> vertex{{
      {"reco_zvtx", ";Jet z vertex [cm];Events", 200, -100, 100},
      {"jet_z_valid", ";Used jet z vertex [cm];Events", 200, -100, 100},
      {"jet_vertex_valid_fraction", ";reco_has_zvtx;Fraction of events", 2, -0.5, 1.5},
      {"n_svtx_mbd_vertices", ";SVTX+MBD vertices;Events", 51, -0.5, 50.5},
      {"n_svtx_only_vertices", ";SVTX-only vertices;Events", 51, -0.5, 50.5},
      {"n_mbd_only_vertices", ";MBD-only vertices;Events", 51, -0.5, 50.5},
      {"jet_vertex_category_fraction", ";Vertex used for jet reconstruction;Fraction of classified jets",
       3, -0.5, 2.5}
  }};
  Long64_t candidates = 0;

  explicit SelectedJetQA(int radius)
    : njet(Form("njet%02d", radius), ";Stored jets in matched events;Events", 61, -0.5, 60.5)
  {
    for (std::size_t i = 0; i < jets.size(); ++i)
    {
      const auto &v = jet_observables[i];
      jets[i].SetDirectory(nullptr);
      jets[i].SetName(Form("unsubjet%02d_%s", radius, v.branch));
      jets[i].SetTitle(Form(";%s;Jets", v.axis));
      jets[i].SetBins(v.bins, v.low, v.high);
    }
    njet.SetDirectory(nullptr);
    for (auto &h : vertex) h.SetDirectory(nullptr);
    vertex[ValidFraction].GetXaxis()->SetBinLabel(1, "0 (invalid)");
    vertex[ValidFraction].GetXaxis()->SetBinLabel(2, "1 (valid)");
    const char *labels[] = {"SVTX-MBD matched", "MBD-only", "SVTX-only"};
    for (int i = 0; i < 3; ++i) vertex[VertexCategory].GetXaxis()->SetBinLabel(i + 1, labels[i]);
  }

  void normalize_vertex_fractions()
  {
    for (const int index : {ValidFraction, VertexCategory})
    {
      auto &h = vertex[index];
      if (h.GetEntries() > 0) h.Scale(1.0 / h.GetEntries());
      h.SetMaximum(1.05);
    }
  }
};

template <typename T>
auto optional_value(TTreeReader &reader, TTree &tree, const char *name)
{
  return tree.GetBranch(name) ? std::make_unique<TTreeReaderValue<T>>(reader, name) : nullptr;
}

struct CategoryQA
{
  std::array<SelectedJetQA, silicon_categories.size()> categories;

  explicit CategoryQA(int radius)
    : categories{SelectedJetQA(radius), SelectedJetQA(radius), SelectedJetQA(radius), SelectedJetQA(radius)}
  {
  }
};

void collect_run(int run, int radius, const TString &pattern, const MatchedChannel &channel,
                 std::vector<CategoryQA> &qa)
{
  const TString path = file_for_run(pattern, run);
  TFile file(path, "READ");
  auto *schema = file.Get<TParameter<int>>("matching_schema");
  auto *stored_run = file.Get<TParameter<int>>("run");
  auto *tree = file.Get<TTree>(matched_tree_names[channel.tree_index]);
  if (file.IsZombie() || file.TestBit(TFile::kRecovered) || !schema ||
      schema->GetVal() < first_readable_matched_schema_version ||
      schema->GetVal() > matched_schema_version || !stored_run || stored_run->GetVal() != run || !tree)
    throw std::runtime_error("Invalid matched candidate input " + std::string(path.Data()));

  tree->SetCacheSize(8 * 1024 * 1024);
  TTreeReader reader(tree);
  TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
  TTreeReaderValue<int> run_number(reader, "runNumber"), event(reader, "eventNumber");
  TTreeReaderValue<int> bc1(reader, "track_1_bunch_crossing"), bc2(reader, "track_2_bunch_crossing");
  const TString particle(channel.particle);
  TTreeReaderValue<float> mass(reader, particle + "_mass");
  TTreeReaderValue<float> eta(reader, particle + "_pseudorapidity"), phi(reader, particle + "_phi");
  TTreeReaderValue<unsigned int> mvtx1(reader, "track_1_MVTX_nHits"), mvtx2(reader, "track_2_MVTX_nHits");
  TTreeReaderValue<unsigned int> intt1(reader, "track_1_INTT_nHits"), intt2(reader, "track_2_INTT_nHits");
  std::unique_ptr<TTreeReaderValue<int>> pdg1, pdg2;
  if (channel.split_species())
  {
    pdg1 = std::make_unique<TTreeReaderValue<int>>(reader, "track_1_PDG_ID");
    pdg2 = std::make_unique<TTreeReaderValue<int>>(reader, "track_2_PDG_ID");
  }

  std::array<std::unique_ptr<TTreeReaderArray<float>>, jet_observables.size()> jets;
  for (std::size_t i = 0; i < jets.size(); ++i)
  {
    const TString branch = TString("jet_") + qa.front().categories.front().jets[i].GetName();
    if (!tree->GetBranch(branch))
      throw std::runtime_error("Missing " + std::string(branch.Data()) + " in " + path.Data());
    jets[i] = std::make_unique<TTreeReaderArray<float>>(reader, branch.Data());
  }

  auto reco_z = optional_value<float>(reader, *tree, "jet_reco_zvtx");
  auto valid_z = optional_value<bool>(reader, *tree, "jet_reco_has_zvtx");
  auto vertex_category = optional_value<int>(reader, *tree, "jet_reco_zvtx_category");
  const char *vertex_counts[] = {"jet_n_svtx_mbd_vertices", "jet_n_svtx_only_vertices", "jet_n_mbd_only_vertices"};
  std::array<std::unique_ptr<TTreeReaderValue<int>>, 3> vertex_multiplicity;
  for (std::size_t i = 0; i < vertex_multiplicity.size(); ++i)
    vertex_multiplicity[i] = optional_value<int>(reader, *tree, vertex_counts[i]);

  std::unordered_map<int, unsigned int> filled_categories;
  std::vector<Jet> eligible;
  std::vector<std::size_t> indices;
  std::optional<Jet> reference;
  std::size_t reference_index = 0;
  int previous_event = -1;
  Long64_t rows = 0;
  while (reader.Next())
  {
    ++rows;
    if (*run_number != run || *event < 0)
      throw std::runtime_error("Invalid candidate event ID in " + std::string(path.Data()));
    if (!pass_pv(*pvz) || *bc1 != 0 || *bc2 != 0 || !(*mass > channel.mass_min && *mass < channel.mass_max) ||
        !(std::abs(*eta) < v0_eta_acceptance) || !std::isfinite(*phi)) continue;

    if (*event != previous_event)
    {
      previous_event = *event;
      eligible.clear();
      indices.clear();
      const auto size = jets[JetEnergy]->GetSize();
      if (jets[JetEta]->GetSize() != size || jets[JetPhi]->GetSize() != size ||
          jets[JetCalibratedPt]->GetSize() != size)
        throw std::runtime_error("Mismatched jet vectors in " + std::string(path.Data()));
      for (std::size_t i = 0; i < size; ++i)
      {
        const Jet jet{(*jets[JetCalibratedPt])[i], (*jets[JetEta])[i], (*jets[JetPhi])[i]};
        if (!eligible_jet((*jets[JetEnergy])[i], jet)) continue;
        eligible.push_back(jet);
        indices.push_back(i);
      }
      std::size_t leading_index = 0;
      reference = pc_reference_jet(eligible, radius / 10.0, cone_radius, &leading_index);
      if (reference) reference_index = indices[leading_index];
    }
    if (!reference || jet_region(jet_pair(*eta, *phi, *reference), cone_radius) != JetRegion::InJet) continue;

    auto &seen = filled_categories[*event];
    const auto selected = classify_silicon(*mvtx1, *mvtx2, *intt1, *intt2);
    const auto fill_species = [&](Species species)
    {
      for (const auto category : {SiliconCategory::Inclusive, selected})
      {
        const int category_index = silicon_index(category);
        auto &plots = qa[species].categories[category_index];
        ++plots.candidates;
        const unsigned int bit = 1u << (species * silicon_categories.size() + category_index);
        if (seen & bit) continue;
        seen |= bit;
        const auto n_stored = jets[JetEnergy]->GetSize();
        for (std::size_t i = 0; i < jets.size(); ++i)
        {
          if (jets[i]->GetSize() != n_stored)
            throw std::runtime_error("Mismatched jet QA vectors in " + std::string(path.Data()));
          const auto value = (*jets[i])[reference_index];
          if (std::isfinite(value)) plots.jets[i].Fill(value);
        }
        plots.njet.Fill(n_stored);
        if (reco_z && std::isfinite(**reco_z))
        {
          plots.vertex[RecoZ].Fill(**reco_z);
          if (valid_z && **valid_z) plots.vertex[ValidZ].Fill(**reco_z);
        }
        if (valid_z) plots.vertex[ValidFraction].Fill(**valid_z);
        if (vertex_category && (!valid_z || **valid_z) && **vertex_category >= 0 && **vertex_category <= 2)
          plots.vertex[VertexCategory].Fill(**vertex_category);
        for (std::size_t i = 0; i < vertex_multiplicity.size(); ++i)
          if (vertex_multiplicity[i]) plots.vertex[SVTXMBDCount + i].Fill(**vertex_multiplicity[i]);
      }
    };
    fill_species(Combined);
    if (pdg1 && pdg2)
    {
      const auto species = identify_species(**pdg1, **pdg2);
      if (species != Combined) fill_species(species);
    }
  }
  if (rows != tree->GetEntries())
    throw std::runtime_error("Incomplete matched candidate read in " + std::string(path.Data()));
}

void save_plots(const TString &folder, const TString &header, const TString &label,
                const std::vector<TH1D *> &plots, const char *overview_name)
{
  if (plots.empty()) return;
  TCanvas canvas("c_selected_jet", "V0-matched jet", 900, 700);
  TCanvas overview("c_selected_jets_overview", "V0-matched jet", 1500, 420 * ((plots.size() + 2) / 3));
  overview.Divide(3, (plots.size() + 2) / 3);
  for (std::size_t i = 0; i < plots.size(); ++i)
  {
    auto &h = *plots[i];
    h.SetLineColor(kBlue + 1);
    h.SetLineWidth(2);
    const TString name = h.GetName();
    const bool log = h.GetMaximum() > 0 && (name.EndsWith("_e") || name.EndsWith("_et") ||
        name.EndsWith("_pt") || name.EndsWith("_pt_calib"));
    h.SetMinimum(log ? 0.5 : 0.0);
    const auto draw = [&](double size)
    {
      gPad->SetLogy(log);
      gPad->SetLeftMargin(0.14);
      gPad->SetTopMargin(0.15);
      h.Draw("hist");
      TLatex text;
      text.SetNDC();
      text.SetTextFont(42);
      text.SetTextAlign(33);
      text.SetTextSize(size);
      const double x = 1 - gPad->GetRightMargin();
      text.DrawLatex(x, 0.98, header);
      text.DrawLatex(x, 0.98 - 1.25 * size, label);
    };
    canvas.cd();
    draw(0.036);
    canvas.SaveAs(folder + "/" + name + ".png");
    overview.cd(i + 1);
    draw(0.044);
  }
  overview.SaveAs(folder + "/" + overview_name);
}

void write_qa(const TString &folder, const TString &dataset, const TString &pattern,
              const std::vector<int> &runs, int radius, const MatchedChannel &channel,
              const char *species_name, const char *species_label, CategoryQA &qa)
{
  gSystem->mkdir(folder, true);
  TFile out(folder + "/jet_histograms.root", "RECREATE");
  if (out.IsZombie()) throw std::runtime_error("Cannot write " + std::string(out.GetName()));
  TNamed("matching_input", pattern.Data()).Write();
  TNamed("input_runs", format_runs(runs).Data()).Write();
  TNamed("jet_radius", Form("%.1f", radius / 10.0)).Write();
  TNamed("v0_species", species_name).Write();
  TNamed("pv_selection", kPVSelection).Write();
  TNamed("v0_selection", Form("%s opposite-sign; abs(primary_vertex_z)<10; both tracks BC0; abs(eta_V0)<1.1; %.3f < mass < %.3f GeV/c^2",
                              channel.particle, channel.mass_min, channel.mass_max)).Write();
  TNamed("jet_selection", jet_selection).Write();
  TNamed("region_selection", Form("in_jet: dR < %.2f to the leading eligible abs(eta_jet)<=0.7 jet with the fit PC overlap veto",
                                  cone_radius)).Write();
  TNamed("jet_counting", "One leading eligible jet per run/event/radius per silicon category; inclusive is the union").Write();
  const TString header = TString::Format("#font[72]{sPHENIX} Internal, %s",
                                         is_run3oo(dataset) ? "run3oo" : "run3pp");
  for (const auto category : silicon_categories)
  {
    auto &data = qa.categories[silicon_index(category)];
    const char *name = silicon_name(category);
    const TString path = folder + "/" + name;
    gSystem->mkdir(path, true);
    TDirectory::TContext context(out.mkdir(name));
    TParameter<Long64_t>("selected_candidates", data.candidates).Write();
    TParameter<Long64_t>("selected_jets", static_cast<Long64_t>(data.njet.GetEntries())).Write();
    std::vector<TH1D *> jet_plots, vertex_plots;
    for (auto &h : data.jets)
    {
      jet_plots.push_back(&h);
      h.Write();
    }
    jet_plots.push_back(&data.njet);
    data.njet.Write();
    data.normalize_vertex_fractions();
    for (auto &h : data.vertex)
    {
      if (h.GetEntries() == 0) continue;
      vertex_plots.push_back(&h);
      h.Write();
    }
    const TString label = TString::Format("anti-#it{k}_{T} R = %.1f, %s, %s", radius / 10.0, species_label, name);
    save_plots(path, header, label, jet_plots, "jet_distributions.png");
    save_plots(path, header, label, vertex_plots, "vertex_distributions.png");
  }
}
void plot_matched_jet_qa(const MatchedChannel &channel, const char *input, double jet_radius,
                         const char *matching_dir, const char *output_dir, const char *run_list)
{
  const char *caller = channel.caller;
  const int selected_radius = jet_radius == 0 ? 0 : jet_radius_code(caller, jet_radius);
  if (jet_radius != 0 && !selected_radius) return;
  const auto dataset = input_directory(input);
  const auto requested = read_run_list(caller, run_list, dataset);
  if (requested.empty()) return;
  const auto pattern = matched_file_pattern(dataset, matching_dir);
  const auto runs = available_runs(caller, {pattern}, requested);
  if (runs.empty()) return;
  const TString output = output_dir ? TString(output_dir) : analysis_directory(dataset, "plot") + "/" + channel.output_name;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  try
  {
    for (const int radius : jet_radii)
    {
      if (selected_radius && selected_radius != radius) continue;
      const std::size_t species_count = channel.split_species() ? std::size(lambda_species) : 1;
      std::vector<CategoryQA> qa;
      qa.reserve(species_count);
      for (std::size_t i = 0; i < species_count; ++i)
        qa.emplace_back(radius);
      for (const int run : runs) collect_run(run, radius, pattern, channel, qa);
      const TString folder = output + TString::Format("/R%02d", radius);
      if (channel.split_species())
      {
        for (std::size_t i = 0; i < species_count; ++i)
          write_qa(folder + "/" + lambda_species[i], dataset, pattern, runs, radius, channel,
                   lambda_species[i], lambda_labels[i], qa[i]);
      }
      else write_qa(folder, dataset, pattern, runs, radius, channel, "Kshort", "K_{S}^{0}", qa.front());
      Info(caller, "Saved %s from %zu matched runs", folder.Data(), runs.size());
    }
  }
  catch (const std::exception &error)
  {
    Error(caller, "%s", error.what());
  }
}
}

void plot_kshort_matched_jet(const char *input = lambda_ks_jet::default_dataset, double jet_radius = 0.4,
                             const char *matching_dir = nullptr, const char *output_dir = nullptr,
                             const char *run_list = nullptr)
{
  plot_matched_jet_qa(kshort_channel, input, jet_radius, matching_dir, output_dir, run_list);
}

void plot_lambda_matched_jet(const char *input = lambda_ks_jet::default_dataset, double jet_radius = 0.4,
                             const char *matching_dir = nullptr, const char *output_dir = nullptr,
                             const char *run_list = nullptr)
{
  plot_matched_jet_qa(lambda_channel, input, jet_radius, matching_dir, output_dir, run_list);
}

void plot_v0_matched_jet(const char *input = lambda_ks_jet::default_dataset, const char *channel = "both",
                         double jet_radius = 0.4, const char *matching_dir = nullptr,
                         const char *output_dir = nullptr, const char *run_list = nullptr)
{
  const TString choice(channel);
  if (choice != "both" && choice != "Kshort" && choice != "Lambda0")
  {
    Error("plot_v0_matched_jet", "channel must be both, Kshort, or Lambda0");
    return;
  }
  if (choice == "both" || choice == "Kshort")
    plot_kshort_matched_jet(input, jet_radius, matching_dir, output_dir, run_list);
  if (choice == "both" || choice == "Lambda0")
    plot_lambda_matched_jet(input, jet_radius, matching_dir, output_dir, run_list);
}
