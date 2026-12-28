#include "../style/DataPanels.h"
#include "../include/merged_run_inputs.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPad.h>
#include <TStyle.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace
{
using namespace lambda_ks_jet;

constexpr int qa_chunks = 6;
constexpr double edgeE[]={-500,-100,-50,-25,-15,-10,-8,-6,-5,-4,-3,-2,-1,-.5,0,.5,1,2,3,4,5,
  6,7,8,9,10,12,14,16,18,20,25,30,35,40,45,50,55,60,65,70,80,90,100,110,120,130,140,150,175,
  200,225,250,275,300,400,500,1000};

struct RadiusQA
{
  const int code;
  std::array<TH1D, 13> hist;

  TString tag() const { return TString::Format("R%02d", code); }

  explicit RadiusQA(int radius) : code(radius)
  {
    const TString prefix = TString::Format("unsubjet%02d_", radius);
    const int nbins[] = {200,220,170,150,120,128,200,150,150,150,61,300,300};
    const double lo[] = {-100,-20,-20,0,-1.5,-TMath::Pi(),0,-1,-1,-1,-0.5,-50,-50};
    const double hi[] = {100,200,150,150,1.5,TMath::Pi(),200,2,2,2,10.5,250,250};
    const char *branches[] = {"e","et","pt","eta","phi","pt_calib","emcal_frac","ihcal_frac","ohcal_frac"};
    const char *axis[] = {";z_{vtx} [cm];Events",";E [GeV];Jets",";E_{T} [GeV];Jets",
        ";p_{T} [GeV/c];Jets",";#eta;Jets",";#phi [rad];Jets",";Calibrated p_{T} [GeV/c];Jets",
        ";EMCal energy fraction;Jets",";IHCal energy fraction;Jets",";OHCal energy fraction;Jets",
        ";N_{jet};Events",";Signed E [GeV];Jets",";Signed E [GeV];Jets"};
    for (std::size_t i = 0; i < hist.size(); ++i)
    {
      auto &h = hist[i];
      h.SetDirectory(nullptr);
      h.SetBins(nbins[i], lo[i], hi[i]);
      h.SetTitle(axis[i]);
      if (i >= 1 && i <= 9) h.SetName(prefix + branches[i - 1]);
    }
    hist[0].SetName("reco_zvtx");
    hist[10].SetName(Form("njet%02d", radius));
    hist[11].SetName("signed_energy_all");
    hist[12].SetName("signed_energy_trigger");
    hist[11].SetBins(static_cast<int>(std::size(edgeE)) - 1, edgeE);
    hist[12].SetBins(static_cast<int>(std::size(edgeE)) - 1, edgeE);
  }
};

enum VertexCount { HasRecoZ, ValidRecoZ, HasVertexFlag, InvalidFlag, FallbackRecoZ, InvalidRecoZ, NonfiniteRecoZ,
                   NonfiniteMarkedValid, HasLeadTiming, LeadTimingSentinel, NonfiniteLeadTiming,
                   HasSubleadTiming, SubleadTimingSentinel, NonfiniteSubleadTiming,
                   JetsSVTXMBD, JetsMBDOnly, JetsSVTXOnly, JetsUnclassifiedVertex, JetsVertexSchemaMissing,
                   VertexCountSize };
constexpr const char *vertex_counts[] = {"events_with_jet_vertex_schema", "valid_jet_z",
    "events_with_jet_vertex_flag", "jet_vertex_flag_false", "fallback_jet_z_equal_zero",
    "other_invalid_finite_jet_z", "nonfinite_jet_z", "nonfinite_jet_z_flag_true",
    "events_with_lead_timing", "lead_timing_9999", "lead_timing_nonfinite",
    "events_with_sublead_timing", "sublead_timing_9999", "sublead_timing_nonfinite",
    "jets_vertex_svtx_mbd", "jets_vertex_mbd_only", "jets_vertex_svtx_only",
    "jets_vertex_unclassified", "jets_vertex_category_branch_missing"};
static_assert(std::size(vertex_counts) == VertexCountSize);

struct QAResults
{
  std::vector<RadiusQA> radii;
  std::array<TH1D, 5> vertex{{
      {"jet_z_valid",";Used jet z vertex [cm];Events",200,-100,100},
      {"jet_vertex_valid_fraction",";reco_has_zvtx;Fraction of events",2,-0.5,1.5},
      {"n_svtx_mbd_vertices",";SVTX+MBD vertices;Events",51,-0.5,50.5},
      {"n_svtx_only_vertices",";SVTX-only vertices;Events",51,-0.5,50.5},
      {"n_mbd_only_vertices",";MBD-only vertices;Events",51,-0.5,50.5}
  }};
  std::array<Long64_t, VertexCountSize> counts{};
  std::vector<int> read, skipped;
  Long64_t entries = 0, triggered = 0;

  QAResults()
  {
    radii.reserve(jet_radii.size());
    for (int radius : jet_radii) radii.emplace_back(radius);
    for (auto &h : vertex) h.SetDirectory(nullptr);
    vertex[1].GetXaxis()->SetBinLabel(1, "0 (invalid)");
    vertex[1].GetXaxis()->SetBinLabel(2, "1 (valid)");
  }
};

template <typename T>
auto optional_value(TTreeReader &reader, TTree &tree, const char *name)
{
  return tree.GetBranch(name) ? std::make_unique<TTreeReaderValue<T>>(reader, name) : nullptr;
}

void collect_run(int run, const TString &pattern, QAResults &output)
{
  const TString path = file_for_run(pattern, run);
  if (gSystem->AccessPathName(path, kReadPermission))
  {
    output.skipped.push_back(run);
    Warning("plot_jet", "Skipping run %d: %s unavailable", run, path.Data());
    return;
  }
  TFile file(path, "READ");
  auto *tree = file.Get<TTree>("jettree");
  if (!tree || file.TestBit(TFile::kRecovered)) throw std::runtime_error("Missing jettree in " + std::string(path));
  tree->SetCacheSize(32 * 1024 * 1024);
  TTreeReader reader(tree);
  TTreeReaderArray<int> trigger(reader, "gl1_trigger_vector_scaled");
  auto reco_z = optional_value<float>(reader, *tree, "reco_zvtx");
  auto valid_z = optional_value<bool>(reader, *tree, "reco_has_zvtx");
  auto vertex_category = optional_value<int>(reader, *tree, "reco_zvtx_category");
  auto lead_timing = optional_value<float>(reader, *tree, "leadingunsubjet04_timing");
  auto sublead_timing = optional_value<float>(reader, *tree, "subleadingunsubjet04_timing");
  const char *vertex_types[] = {"n_svtx_mbd_vertices", "n_svtx_only_vertices", "n_mbd_only_vertices"};
  std::array<std::unique_ptr<TTreeReaderValue<int>>, 3> vertex_multiplicity;
  for (std::size_t i = 0; i < vertex_multiplicity.size(); ++i)
    vertex_multiplicity[i] = optional_value<int>(reader, *tree, vertex_types[i]);
  std::array<std::array<std::unique_ptr<TTreeReaderArray<float>>, 9>, jet_radii.size()> jets;
  for (std::size_t r = 0; r < jets.size(); ++r)
    for (std::size_t j = 0; j < jets[r].size(); ++j)
    {
      const char *name = output.radii[r].hist[j + 1].GetName();
      if (!tree->GetBranch(name)) throw std::runtime_error("Missing " + std::string(name) + " in " + path.Data());
      jets[r][j] = std::make_unique<TTreeReaderArray<float>>(reader, name);
    }

  constexpr int trigger_bits[] = {12,15,20,21,22,23,32,33,34};
  Long64_t entries = 0;
  while (reader.Next())
  {
    ++entries;
    if (trigger.GetSize() != 64) throw std::runtime_error("Expected 64 scaled trigger flags");
    bool selected = false;
    for (int bit : trigger_bits)
      if (trigger[bit] == 1) { selected = true; break; }
    if (selected) ++output.triggered;
    const int category = selected && vertex_category && (!valid_z || **valid_z) ? **vertex_category : -1;
    for (std::size_t r = 0; r < jets.size(); ++r)
    {
      auto &h = output.radii[r].hist;
      // Apply the analysis jet-axis acceptance to jet spectra, keeping
      // the unconditioned event-level vertex QA below.
      const auto nall = jets[r][3]->GetSize();
      for (const auto &v : jets[r])
        if (v->GetSize() != nall) throw std::runtime_error("Jet QA input vector length mismatch");
      std::size_t n_jets = 0;
      for (std::size_t i=0; i<nall; ++i)
      {
        if (!(std::abs((*jets[r][3])[i]) <= 0.7)) continue;
        ++n_jets;
        const float energy = (*jets[r][0])[i];
        if (std::isfinite(energy)) {
          h[11].Fill(energy);
          if (selected) h[12].Fill(energy);
        }
        if (!selected) continue;
        for (std::size_t j=0; j<jets[r].size(); ++j) {
          const float value = (*jets[r][j])[i];
          if (std::isfinite(value)) h[j+1].Fill(value);
        }
      }
      if (!selected || n_jets == 0) continue;
      if (!vertex_category) output.counts[JetsVertexSchemaMissing] += n_jets;
      else if (category >= 0 && category <= 2) output.counts[JetsSVTXMBD + category] += n_jets;
      else output.counts[JetsUnclassifiedVertex] += n_jets;
      if (reco_z && std::isfinite(**reco_z)) h[0].Fill(**reco_z);
      h[10].Fill(n_jets);
    }

    auto &count = output.counts;
    if (valid_z)
    {
      ++count[HasVertexFlag];
      output.vertex[1].Fill(**valid_z ? 1 : 0);
      if (!**valid_z) ++count[InvalidFlag];
    }
    if (reco_z && valid_z)
    {
      ++count[HasRecoZ];
      const float z = **reco_z;
      if (!std::isfinite(z))
      {
        ++count[NonfiniteRecoZ];
        if (**valid_z) ++count[NonfiniteMarkedValid];
      }
      else if (**valid_z) { ++count[ValidRecoZ]; output.vertex[0].Fill(z); }
      else if (z == 0) ++count[FallbackRecoZ];
      else ++count[InvalidRecoZ];
    }
    for (std::size_t i = 0; i < vertex_multiplicity.size(); ++i)
      if (vertex_multiplicity[i]) output.vertex[i + 2].Fill(**vertex_multiplicity[i]);
    if (lead_timing)
    {
      ++count[HasLeadTiming];
      if (**lead_timing == 9999) ++count[LeadTimingSentinel];
      else if (!std::isfinite(**lead_timing)) ++count[NonfiniteLeadTiming];
    }
    if (sublead_timing)
    {
      ++count[HasSubleadTiming];
      if (**sublead_timing == 9999) ++count[SubleadTimingSentinel];
      else if (!std::isfinite(**sublead_timing)) ++count[NonfiniteSubleadTiming];
    }
  }
  if (entries != tree->GetEntries()) throw std::runtime_error("Incomplete jet QA read in " + std::string(path));
  output.entries += entries;
  output.read.push_back(run);
}

void write_metadata(QAResults &data, const TString &pattern)
{
  TNamed("jet_fiducial","abs(eta_jet)<=0.7 for jets; vertex distributions count events").Write();
  TNamed("input_pattern", pattern.Data()).Write();
  TNamed("runs_read", format_runs(data.read).Data()).Write();
  TNamed("runs_skipped", format_runs(data.skipped).Data()).Write();
  TParameter<Long64_t>("events_read", data.entries).Write();
  TParameter<Long64_t>("events_trigger_selected", data.triggered).Write();
}

void write_vertex(QAResults &data)
{
  for (auto &h : data.vertex) h.Write();
  for (std::size_t i = 0; i < data.counts.size(); ++i)
    TParameter<Long64_t>(vertex_counts[i], data.counts[i]).Write();
}

void write_partial(QAResults &data, const TString &path, const TString &pattern)
{
  TFile output(path, "RECREATE");
  if (output.IsZombie()) throw std::runtime_error("Could not write " + std::string(path));
  write_metadata(data, pattern);
  for (auto &radius : data.radii)
  {
    TDirectory::TContext context(output.mkdir(radius.tag()));
    for (auto &h : radius.hist) h.Write();
  }
  TDirectory::TContext context(output.mkdir("vertex"));
  write_vertex(data);
}

void add_partial(QAResults &data, const TString &path, const TString &pattern)
{
  TFile input(path, "READ");
  auto *source = input.Get<TNamed>("input_pattern");
  if (input.IsZombie() || !source || pattern != source->GetTitle())
    throw std::runtime_error("Invalid QA partial " + std::string(path));
  for (const auto &entry : {std::pair{"runs_read", &data.read}, std::pair{"runs_skipped", &data.skipped}})
  {
    auto *runs = input.Get<TNamed>(entry.first);
    if (!runs) throw std::runtime_error("Missing run metadata in " + std::string(path));
    int run;
    std::istringstream stream(runs->GetTitle());
    while (stream >> run) entry.second->push_back(run);
  }
  const auto count = [&](const TString &key, bool optional = false)
  {
    auto *value = input.Get<TParameter<Long64_t>>(key);
    if (!value && optional) return Long64_t{0};
    if (!value) throw std::runtime_error("Missing QA counter " + std::string(key));
    return value->GetVal();
  };
  const auto add = [&](const TString &folder, TH1D &hist)
  {
    auto *source_hist = input.Get<TH1D>(folder + "/" + hist.GetName());
    if (!source_hist || !hist.Add(source_hist))
      throw std::runtime_error("Incompatible QA partial " + std::string(path));
  };
  data.entries += count("events_read");
  data.triggered += count("events_trigger_selected");
  for (auto &radius : data.radii)
    for (auto &hist : radius.hist) add(radius.tag(), hist);
  for (auto &h : data.vertex) add("vertex", h);
  if (!input.Get(TString("vertex/") + vertex_counts[JetsSVTXMBD]))
    Warning("plot_jet", "Partial %s predates jet vertex categories", path.Data());
  for (std::size_t i = 0; i < data.counts.size(); ++i)
    data.counts[i] += count(TString("vertex/") + vertex_counts[i], i >= JetsSVTXMBD);
}

void jet_frame(TH1D& h, const TString& folder, bool oo, int radius=0)
{
  const TString key=h.GetName();
  const bool log=key.EndsWith("_e") || key.EndsWith("_et") || key.EndsWith("_pt") ||
                 key.EndsWith("_pt_calib") || key.BeginsWith("signed_energy");
  TCanvas c("jet_frame","",1024,808);
  lfplot::series({&h},log);
  lfplot::stamp(oo);
  TString cut="All events";
  if(radius) cut=key=="signed_energy_all"?"Before trigger selection":"Trigger selected";
  if(key=="jet_vertex_category_fraction")cut="Trigger selected, all jet radii";
  if(key=="jet_z_valid")cut="Events with a valid jet vertex";
  lfplot::note(.927,.894,radius?Form("Anti-k_{T} R = %.1f, |#eta_{jet}| #leq 0.7",radius*.1):"Jet vertex",.038,32);
  lfplot::note(.927,.831,cut,.036,32);
  if(key=="jet_vertex_category_fraction")lfplot::note(.20,.759,"Fractions only, no uncertainties stored",.032);
  lfplot::save(c,folder+"/"+key+".png");
}

void draw_histograms(const TString &folder, TH1D *hist, unsigned size, const char *overview_name,
                     const TString &header, int radius = 0)
{
  const bool oo=header.Contains("run3oo");
  TCanvas overview("c_jet_qa_overview","",1850,radius?2770:1460);
  lfplot::shared(oo,radius?Form("Anti-k_{T} R = %.1f",radius*.1):"Jet vertex",
                  radius?"|#eta_{jet}| #leq 0.7, triggered":"Event level");
  for(unsigned i=0;i<size;++i){
    auto &h=hist[i];
    jet_frame(h,folder,oo,radius);
    const TString name=h.GetName();
    const bool log=name.EndsWith("_e")||name.EndsWith("_et")||name.EndsWith("_pt")||
       name.EndsWith("_pt_calib")||name.BeginsWith("signed_energy");
    lfplot::panel(overview,i,3,(size+2)/3);
    lfplot::series({&h},log,true);
    lfplot::note(.31,.927,Form("(%c) %s",'a'+i,name=="signed_energy_all"?"Before trigger cut":""),.047);
  }
  lfplot::save(overview,folder+"/"+overview_name);
}

void plot_vertex_categories(const QAResults &data, const TString &folder, const TString &header)
{
  const auto &counts = data.counts;
  const auto total = counts[JetsSVTXMBD] + counts[JetsMBDOnly] + counts[JetsSVTXOnly];
  if (!total)
  {
    Warning("plot_jet", "Vertex category plot unavailable: no selected jets with a recorded vertex category");
    return;
  }
  if (counts[JetsVertexSchemaMissing])
    Warning("plot_jet", "Excluding %lld jets without the vertex category branch", counts[JetsVertexSchemaMissing]);

  TH1D hist("jet_vertex_category_fraction", ";Vertex used for jet reconstruction;Fraction of classified jets",
            3, -0.5, 2.5);
  hist.SetDirectory(nullptr);
  hist.SetStats(false);
  hist.SetMinimum(0);
  hist.SetMaximum(1.05);
  hist.SetLineColor(kBlue + 1);
  hist.SetLineWidth(2);
  hist.SetFillColor(kAzure - 9);
  hist.Sumw2();
  const char *labels[] = {"0  SVTX-MBD matched", "1  MBD-only", "2  SVTX-only"};
  for (int i = 0; i < 3; ++i)
  {
    hist.GetXaxis()->SetBinLabel(i + 1, labels[i]);
    hist.SetBinContent(i + 1, static_cast<double>(counts[JetsSVTXMBD + i]) / total);
  }
  hist.SetEntries(total);
  hist.Write();

  jet_frame(hist,folder,header.Contains("run3oo"));
}

void write_qa(QAResults &data, const TString &folder, const TString &pattern, const TString &dataset)
{
  const TString header = TString::Format("#font[72]{sPHENIX} Internal, %s",
                                         is_run3oo(dataset) ? "run3oo" : "run3pp");
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  for (auto &radius : data.radii)
  {
    const TString path = folder + "/" + radius.tag();
    gSystem->mkdir(path, true);
    TFile output(path + "/jet_histograms.root", "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Could not create jet QA file");
    auto &hist = radius.hist;
    write_metadata(data, pattern);
    TNamed("jet_radius", TString::Format("%.1f", radius.code / 10.0).Data()).Write();
    TParameter<Long64_t>("events_with_jets", std::llround(hist[10].GetEntries())).Write();
    for (auto &h : hist) h.Write();
    draw_histograms(path, hist.data(), hist.size(), "jet_distributions.png", header, radius.code);
  }
  const TString vertices = folder + "/vertex";
  gSystem->mkdir(vertices, true);
  TFile output(vertices + "/vertex_histograms.root", "RECREATE");
  if (output.IsZombie()) throw std::runtime_error("Could not create vertex QA file");
  write_metadata(data, pattern);
  auto &validity = data.vertex[1];
  // Normalize once, after all runs or partials have been summed.
  if (data.counts[HasVertexFlag] > 0) validity.Scale(1.0 / data.counts[HasVertexFlag]);
  validity.SetMaximum(1.05);
  write_vertex(data);
  plot_vertex_categories(data, vertices, header);
  draw_histograms(vertices, data.vertex.data(), data.vertex.size(), "vertex_distributions.png", header);
  std::ofstream summary((folder + "/summary.json").Data());
  if (!summary) throw std::runtime_error("Could not write jet QA summary");
  summary << "{\"input_pattern\":" << std::quoted(pattern.Data())
          << ",\"input_runs\":" << std::quoted(format_runs(data.read).Data())
          << ",\"skipped_runs\":" << std::quoted(format_runs(data.skipped).Data())
          << ",\"events_read\":" << data.entries << ",\"events_trigger_selected\":" << data.triggered;
  for (std::size_t i = 0; i < data.counts.size(); ++i)
    summary << ",\"" << vertex_counts[i] << "\":" << data.counts[i];
  summary << "}\n";
}
}

void plot_jet(const char *input = lambda_ks_jet::default_dataset, int part = -2,
              const char *work = nullptr, const char *output = nullptr, const char *run_list = nullptr)
{
  using namespace lambda_ks_jet;
  lfplot::init();
  const auto dataset = input_directory(input);
  const auto requested = read_run_list("plot_jet", run_list, dataset);
  if (requested.empty()) return;
  const auto pattern = file_pattern(dataset, "jet");
  const auto folder = output ? TString(output) : qa_directory(dataset, "jet");
  try
  {
    if (part < -2 || part >= qa_chunks || (part != -2 && !work))
      throw std::runtime_error("Choose part -2 for a full run, or specify a work directory for parts -1 to 5");
    QAResults results;
    if (part >= 0)
    {
      gSystem->mkdir(work, true);
      for (std::size_t i = part; i < requested.size(); i += qa_chunks) collect_run(requested[i], pattern, results);
      write_partial(results, TString::Format("%s/jet_part_%d.root", work, part), pattern);
      return;
    }
    if (part == -1)
    {
      for (int i = 0; i < qa_chunks; ++i)
        add_partial(results, TString::Format("%s/jet_part_%d.root", work, i), pattern);
      auto expected = requested;
      auto seen = results.read;
      seen.insert(seen.end(), results.skipped.begin(), results.skipped.end());
      std::sort(expected.begin(), expected.end());
      std::sort(seen.begin(), seen.end());
      if (expected != seen) throw std::runtime_error("QA partitions are incomplete, overlap, or use different run lists");
    }
    else
      for (int run : requested) collect_run(run, pattern, results);
    if (!results.entries) throw std::runtime_error("No jet events read");
    write_qa(results, folder, pattern, dataset);
    Info("plot_jet", "Saved jet and vertex QA in %s", folder.Data());
  }
  catch (const std::exception &error)
  {
    Error("plot_jet", "%s", error.what());
  }
}
