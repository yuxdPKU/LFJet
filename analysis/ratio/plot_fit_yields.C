#include "../include/jet_mass_spectra.h"
#include "../include/ppg16_ratio.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <vector>

namespace
{
struct Yield
{
  double value = std::numeric_limits<double>::quiet_NaN();
  double error = std::numeric_limits<double>::quiet_NaN();

  bool valid() const
  {
    return std::isfinite(value) && std::isfinite(error) && error >= 0;
  }
};

struct PtBin
{
  double low, high;
};

struct BinYield
{
  PtBin bin;
  Yield yield;
};

bool same_bin(const PtBin &a, const PtBin &b)
{
  return std::abs(a.low - b.low) < 1e-8 && std::abs(a.high - b.high) < 1e-8;
}

bool read_yields(TFile &file, const TString &tree_name, std::vector<BinYield> &yields, bool require_quality = true)
{
  auto *tree = file.Get<TTree>(tree_name.Data());
  if (!tree)
  {
    Error("plot_fit_yields", "Missing tree %s in %s", tree_name.Data(), file.GetName());
    return false;
  }
  TTreeReader reader(tree);
  TTreeReaderValue<double> low(reader, "pt_low"), high(reader, "pt_high");
  TTreeReaderValue<Bool_t> ok(reader, "fit_ok");
  TTreeReaderValue<double> value(reader, "N_signal"), error(reader, "N_signal_error");
  auto state = tree->GetBranch("state") ? std::make_unique<TTreeReaderValue<std::string>>(reader, "state") : nullptr;
  while (reader.Next())
  {
    const PtBin bin{*low, *high};
    if (!std::isfinite(bin.low) || !std::isfinite(bin.high) || bin.high <= bin.low ||
        std::any_of(yields.begin(), yields.end(), [&](const BinYield &point) { return same_bin(point.bin, bin); }))
    {
      Error("plot_fit_yields", "Invalid or repeated pT bin in %s:%s", file.GetName(), tree_name.Data());
      return false;
    }
    const Yield signal{*value, *error};
    const bool accepted = !require_quality || (*ok && (!state || **state == "ok"));
    yields.push_back({bin, accepted && signal.valid() && signal.value >= 0 ? signal : Yield{}});
  }
  if (yields.empty() || yields.size() != static_cast<std::size_t>(tree->GetEntries()))
  {
    Error("plot_fit_yields", "Empty or unreadable fit summary in %s:%s", file.GetName(), tree_name.Data());
    return false;
  }
  return true;
}

Yield find_yield(const std::vector<BinYield> &points, const PtBin &bin)
{
  const auto found = std::find_if(points.begin(), points.end(), [&](const BinYield &p) { return same_bin(p.bin, bin); });
  return found != points.end() ? found->yield : Yield{};
}

Yield subtract_yield(Yield in_jet, Yield pc, double scale)
{
  if (!in_jet.valid() || !pc.valid()) return {};
  return {in_jet.value - scale * pc.value, std::hypot(in_jet.error, scale * pc.error)};
}

Yield yield_ratio(Yield numerator, Yield denominator)
{
  if (!numerator.valid() || !denominator.valid() || denominator.value <= 0) return {};
  const double value = numerator.value / denominator.value;
  return {value, std::hypot(numerator.error / denominator.value, value * denominator.error / denominator.value)};
}

Yield sum_yields(Yield first, Yield second)
{
  if (!first.valid() || !second.valid()) return {};
  return {first.value + second.value, std::hypot(first.error, second.error)};
}

void add_point(TGraphErrors &graph, const PtBin &bin, Yield yield)
{
  if (!yield.valid()) return;
  const int i = graph.GetN();
  graph.SetPoint(i, (bin.low + bin.high) / 2, yield.value);
  graph.SetPointError(i, (bin.high - bin.low) / 2, yield.error);
}

void draw_yields(const char *name, const char *y_title, const TString &output_dir,
                 double xmin, double xmax, TGraphErrors &first, const char *first_label,
                 TGraphErrors *second = nullptr, const char *second_label = nullptr)
{
  double ymin = 0.0, ymax = 0.0;
  TGraphErrors *graphs[] = {&first, second};
  for (auto *graph : graphs)
  {
    if (!graph) continue;
    for (int i = 0; i < graph->GetN(); ++i)
    {
      const double value = graph->GetPointY(i), error = graph->GetErrorY(i);
      ymin = std::min(ymin, value - error);
      ymax = std::max(ymax, value + error);
    }
  }
  TCanvas canvas(Form("c_%s", name), name, 900, 700);
  canvas.SetLeftMargin(0.15);
  auto *axis = canvas.DrawFrame(xmin, 1.25 * ymin, xmax, ymax > 0 ? 1.25 * ymax : 1.0);
  axis->SetStats(false);
  axis->SetTitle(Form(";p_{T} (GeV/c);%s", y_title));
  first.Draw("P same");
  if (second) second->Draw("P same");
  TLegend legend(0.53, 0.76, 0.86, 0.89);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  if (first_label) legend.AddEntry(&first, first_label, "p");
  if (second_label) legend.AddEntry(second, second_label, "p");
  if (first_label || second_label) legend.Draw();
  if (first.GetN() == 0 && (!second || second->GetN() == 0))
  {
    TLatex label;
    label.SetNDC();
    label.DrawLatex(0.27, 0.50, "No valid fit bins");
  }
  canvas.SaveAs(Form("%s/%s.png", output_dir.Data(), name));
}

bool valid_jet_pt_group(const TString &group)
{
  return group == "pt5_inf" || group == "pt5_10" || group == "pt10_inf";
}

TString ratio_folder(const TString &dataset, int radius, const TString &region, const char *category,
                     const TString &pt_group)
{
  TString path = lambda_ks_jet::analysis_directory(dataset, "ratio") +
      TString::Format("/R%02d/", radius) + region + "/" + category;
  if (pt_group != "pt5_inf") path += "/" + pt_group;
  return path;
}

void read_inclusive_ratio(const TString &dataset, const char *category, TGraphErrors &graph)
{
  const auto folder = lambda_ks_jet::analysis_directory(dataset, "fit") + "/inclusive/match_from_qa";
  const TString ks_path = folder + "/ks_fits.root", lambda_path = folder + "/lambda_fits.root";
  if (gSystem->AccessPathName(ks_path, kReadPermission) || gSystem->AccessPathName(lambda_path, kReadPermission)) return;
  TFile ks(ks_path, "READ"), lambda(lambda_path, "READ");
  if (ks.IsZombie() || lambda.IsZombie()) return;

  const TString prefix = TString(category) + "/";
  if (!ks.GetDirectory(category) || !lambda.GetDirectory(category)) return;
  for (const char *key : {"input_runs", "signal_yield_range"})
  {
    const auto *a = ks.Get<TNamed>(key);
    const auto *b = lambda.Get<TNamed>(key);
    if (!a || !b || TString(a->GetTitle()) != b->GetTitle())
    {
      Warning("plot_fit_yield_comparison", "Inclusive fit inputs disagree in %s", key);
      return;
    }
  }
  std::vector<BinYield> kshort, particles, antiparticles;
  // The non-jet overlay includes finite fitted yields even when the shape quality flag failed.
  if (!read_yields(ks, prefix + "fit_summary", kshort, false) ||
      !read_yields(lambda, prefix + "Lambda/fit_summary", particles, false) ||
      !read_yields(lambda, prefix + "LambdaBar/fit_summary", antiparticles, false)) return;
  for (const auto &point : kshort)
  {
    const auto sum = sum_yields(find_yield(particles, point.bin), find_yield(antiparticles, point.bin));
    add_point(graph, point.bin, yield_ratio(sum, {2 * point.yield.value, 2 * point.yield.error}));
  }
  Info("plot_fit_yield_comparison", "%s: %d inclusive V0 ratio points", category, graph.GetN());
}

void draw_ppg16_comparison(const TString &dataset, int radius, const char *category, const TString &pt_group)
{
  using namespace lambda_ks_jet;
  const TString in_path = ratio_folder(dataset, radius, "in_jet", category, pt_group) + "/yield_comparison.root";
  const TString pc_path = ratio_folder(dataset, radius, "out_of_jet", category, pt_group) + "/yield_comparison.root";
  TFile in_file(in_path, "READ"), pc_file(pc_path, "READ");
  auto *in = in_file.Get<TGraphErrors>("LambdaSumOver2Kshort");
  auto *pc = pc_file.Get<TGraphErrors>("LambdaSumOver2Kshort");
  const auto *control = pc_file.Get<TNamed>("control_region");
  if (in_file.IsZombie() || pc_file.IsZombie() || !in || !pc ||
      !control || TString(control->GetTitle()) != pc_control_region)
  {
    Warning("plot_fit_yield_comparison", "Missing or incompatible in-jet or PC ratio for %s/%s", category, pt_group.Data());
    return;
  }
  for (const char *key : {"Kshort_input", "Lambda_input", "jet_pt_group", "signal_yield_range"})
  {
    const auto *a = in_file.Get<TNamed>(key);
    const auto *b = pc_file.Get<TNamed>(key);
    if (!a || !b || TString(a->GetTitle()) != b->GetTitle())
    {
      Error("plot_fit_yield_comparison", "In-jet and PC ratio inputs differ in %s for %s/%s", key, category, pt_group.Data());
      return;
    }
  }

  TGraphErrors inclusive;
  read_inclusive_ratio(dataset, category, inclusive);
  TGraphAsymmErrors reference;
  for (const auto &point : ppg16::points)
  {
    const int i = reference.GetN();
    reference.SetPoint(i, point.pt, point.ratio);
    reference.SetPointError(i, point.pt - point.pt_low, point.pt_high - point.pt, point.error_low, point.error_high);
  }

  double xmin = v0_pt_edges.front(), xmax = v0_pt_edges.back();
  double ymin = 0, ymax = 0;
  TGraph *graphs[] = {in, pc, &reference, &inclusive};
  const int colors[] = {kRed + 1, kGreen + 3, kBlue + 1, kBlack};
  const int markers[] = {20, 25, 34, 33};
  for (std::size_t g = 0; g < std::size(graphs); ++g)
  {
    auto *graph = graphs[g];
    graph->SetMarkerStyle(markers[g]);
    graph->SetMarkerColor(colors[g]);
    graph->SetLineColor(colors[g]);
    graph->SetLineWidth(2);
    for (int i = 0; i < graph->GetN(); ++i)
    {
      xmin = std::min(xmin, graph->GetPointX(i) - graph->GetErrorXlow(i));
      xmax = std::max(xmax, graph->GetPointX(i) + graph->GetErrorXhigh(i));
      ymin = std::min(ymin, graph->GetPointY(i) - graph->GetErrorYlow(i));
      ymax = std::max(ymax, graph->GetPointY(i) + graph->GetErrorYhigh(i));
    }
  }

  TCanvas canvas("c_ppg16_jet_ratio", "V0 yield ratio comparison", 1000, 750);
  canvas.SetLeftMargin(0.15);
  canvas.SetBottomMargin(0.13);
  const double span = ymax - ymin;
  const bool has_inclusive = inclusive.GetN() > 0;
  auto *axis = canvas.DrawFrame(xmin - 0.05, ymin, xmax + 0.12, ymax + (has_inclusive ? 0.37 : 0.28) * span);
  axis->SetStats(false);
  axis->SetTitle(";V^{0} p_{T} (GeV/c);(#Lambda + #bar{#Lambda}) / (2 K_{S}^{0})");
  const std::array<TGraph *, 4> draw_order = {pc, &reference, &inclusive, in};
  for (auto *graph : draw_order)
    if (graph->GetN()) graph->Draw("P same");

  const char *pt_label = pt_group == "pt5_10" ? "5 < p_{T}^{jet} #leq 10 GeV/c" :
                         pt_group == "pt10_inf" ? "p_{T}^{jet} > 10 GeV/c" : "p_{T}^{jet} > 5 GeV/c";
  TLatex label;
  label.SetNDC();
  label.SetTextSize(0.032);
  label.DrawLatex(0.15, 0.93, Form("#font[72]{sPHENIX} Internal, %s", is_run3oo(dataset) ? "run3oo" : "run3pp"));
  label.DrawLatex(0.17, 0.85, Form("Anti-k_{T} R = %.1f", radius / 10.0));
  label.DrawLatex(0.17, 0.80, Form("%s, |#eta_{jet}| #leq 0.7", pt_label));
  TLegend legend(0.46, has_inclusive ? 0.64 : 0.69, 0.89, 0.88);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.030);
  legend.SetMargin(0.16);
  legend.AddEntry(in, "In jets, no corr.", "lep");
  legend.AddEntry(pc, "Perpendicular cone, no corr.", "lep");
  if (has_inclusive) legend.AddEntry(&inclusive, "Inclusive (BC=0), no corr.", "lep");
  legend.AddEntry(&reference, Form("PPG-16, w/ corr. (%s)", ppg16::result_date), "lep");
  legend.Draw();

  const auto folder = ratio_folder(dataset, radius, "comparison", category, pt_group);
  gSystem->mkdir(folder, true);
  canvas.SaveAs(folder + "/lambda_over_2kshort_in_jet_pc_ppg16.png");
}
}

void plot_fit_yield_comparison(const char *input = lambda_ks_jet::default_dataset, double jet_radius = 0.4,
                               const char *category = "all", const char *jet_pt_group = "pt5_inf")
{
  using namespace lambda_ks_jet;
  const TString selection(category), pt_group(jet_pt_group);
  const auto radius = jet_radius_code("plot_fit_yield_comparison", jet_radius);
  if (!radius) return;
  if (!valid_jet_pt_group(pt_group))
  {
    Error("plot_fit_yield_comparison", "Jet pT group must be pt5_inf, pt5_10 or pt10_inf");
    return;
  }
  const auto dataset = input_directory(input);
  for (auto silicon : silicon_categories)
    if (selection == "all" || selection == silicon_name(silicon))
      draw_ppg16_comparison(dataset, radius, silicon_name(silicon), pt_group);
}

void plot_fit_yields(const char *input = lambda_ks_jet::default_dataset,
                     const char *jet_region = "all", double jet_radius = 0.4,
                     const char *ks_result = nullptr, const char *lambda_result = nullptr, const char *category = "all",
                     const char *jet_pt_group = "pt5_inf")
{
  using namespace lambda_ks_jet;
  const TString dataset = input_directory(input);
  const TString region(jet_region);
  if (region.IsNull() || region == "all")
  {
    for (const char *name : jet_region_names)
      plot_fit_yields(input, name, jet_radius, ks_result, lambda_result, category, jet_pt_group);
    plot_fit_yields(input, ue_subtracted_region, jet_radius, ks_result, lambda_result, category, jet_pt_group);
    plot_fit_yield_comparison(input, jet_radius, category, jet_pt_group);
    return;
  }
  const bool subtract_ue = region == ue_subtracted_region;
  if (region != "in_jet" && region != "out_of_jet" && !subtract_ue)
  {
    Error("plot_fit_yields", "Jet region must be all, in_jet, out_of_jet or in_jet_UEsub");
    return;
  }
  const TString pt_group(jet_pt_group);
  if (!valid_jet_pt_group(pt_group))
  {
    Error("plot_fit_yields", "Jet pT group must be pt5_inf, pt5_10 or pt10_inf");
    return;
  }
  const int radius_code = jet_radius_code("plot_fit_yields", jet_radius);
  if (!radius_code) return;
  const TString radius_path = TString::Format("R%02d", radius_code);
  const TString fit_folder = analysis_directory(dataset, "fit") + "/" + radius_path;
  const TString ks_default = fit_folder + "/ks_fits.root";
  const TString lambda_default = fit_folder + "/lambda_fits.root";
  TFile ks_file(ks_result ? ks_result : ks_default.Data(), "READ");
  TFile lambda_file(lambda_result ? lambda_result : lambda_default.Data(), "READ");
  if (ks_file.IsZombie() || lambda_file.IsZombie()) return;
  const auto yield_range = [](TFile &file)
  {
    const auto *range = file.Get<TNamed>("signal_yield_range");
    // Earlier fit files stored signal-window yields without this metadata.
    return TString(range ? range->GetTitle() : "signal_window");
  };
  const TString signal_range = yield_range(ks_file);
  if (signal_range != yield_range(lambda_file))
  {
    Error("plot_fit_yields", "The Kshort and Lambda fit files use different signal-yield definitions");
    return;
  }

  const auto *ks_control = ks_file.Get<TNamed>("control_region");
  const auto *lambda_control = lambda_file.Get<TNamed>("control_region");
  const TString control = ks_control ? ks_control->GetTitle() : "";
  if (control != (lambda_control ? lambda_control->GetTitle() : ""))
  {
    Error("plot_fit_yields", "Kshort and Lambda were fitted with different control regions");
    return;
  }
  double ue_scale = 0.0;
  if (subtract_ue)
  {
    if (control != pc_control_region)
    {
      Warning("plot_fit_yields", "In-jet UE subtraction requires fit files from the two perpendicular cones");
      return;
    }
    const auto *ks_scale = ks_file.Get<TParameter<double>>("ue_area_scale");
    const auto *lambda_scale = lambda_file.Get<TParameter<double>>("ue_area_scale");
    const auto *ks_selection = ks_file.Get<TNamed>("region_selection");
    const auto *lambda_selection = lambda_file.Get<TNamed>("region_selection");
    if (!ks_scale || !lambda_scale || !std::isfinite(ks_scale->GetVal()) ||
        !std::isfinite(lambda_scale->GetVal()) || ks_scale->GetVal() <= 0.0 ||
        std::abs(ks_scale->GetVal() - lambda_scale->GetVal()) > 1.e-12 ||
        !ks_selection || !lambda_selection || TString(ks_selection->GetTitle()) != lambda_selection->GetTitle())
    {
      Error("plot_fit_yields", "Kshort and Lambda must have the same perpendicular-cone selection and area scale");
      return;
    }
    ue_scale = ks_scale->GetVal();
  }

  const auto *ks_runs = ks_file.Get<TNamed>("input_runs");
  const auto *lambda_runs = lambda_file.Get<TNamed>("input_runs");
  if (ks_runs && lambda_runs && TString(ks_runs->GetTitle()) != lambda_runs->GetTitle())
  {
    if (subtract_ue)
    {
      Error("plot_fit_yields", "In-jet UE subtraction requires matching Kshort and Lambda run lists");
      return;
    }
    Warning("plot_fit_yields", "Kshort and Lambda fits use different run lists; check the exposure before interpreting the ratio");
  }
  if (TString(category) == "all")
  {
    for (const auto group : silicon_categories)
      plot_fit_yields(input, jet_region, jet_radius, ks_result, lambda_result, silicon_name(group), jet_pt_group);
    return;
  }
  using SpeciesYields = std::array<std::vector<BinYield>, 3>;
  const auto read_region = [&](const TString &fit_region, SpeciesYields &yields)
  {
    TString prefix = fit_region + "/" + category + "/";
    if (pt_group != "pt5_inf") prefix += pt_group + "/";
    return read_yields(ks_file, prefix + "fit_summary", yields[0]) &&
           read_yields(lambda_file, prefix + "Lambda/fit_summary", yields[1]) &&
           read_yields(lambda_file, prefix + "LambdaBar/fit_summary", yields[2]);
  };
  SpeciesYields selected, pc;
  if (!read_region(subtract_ue ? TString("in_jet") : region, selected) ||
      (subtract_ue && !read_region("out_of_jet", pc))) return;
  const auto species_yield = [&](std::size_t species, const PtBin &bin)
  {
    const auto in_region = find_yield(selected[species], bin);
    return subtract_ue ? subtract_yield(in_region, find_yield(pc[species], bin), ue_scale) : in_region;
  };

  std::vector<PtBin> bins;
  for (const auto &points : selected)
    for (const auto &point : points)
      if (std::none_of(bins.begin(), bins.end(), [&](const PtBin &bin) { return same_bin(bin, point.bin); }))
        bins.push_back(point.bin);
  std::sort(bins.begin(), bins.end(), [](const PtBin &a, const PtBin &b)
  {
    return a.low < b.low || (a.low == b.low && a.high < b.high);
  });
  const double xmin = bins.front().low;
  const double xmax = std::max_element(bins.begin(), bins.end(), [](const PtBin &a, const PtBin &b)
  {
    return a.high < b.high;
  })->high;

  const auto output_dir = ratio_folder(dataset, radius_code, region, category, pt_group);
  gSystem->mkdir(output_dir.Data(), true);
  TFile output(Form("%s/yield_comparison.root", output_dir.Data()), "RECREATE");
  if (output.IsZombie()) return;
  std::ofstream csv(Form("%s/yield_comparison.csv", output_dir.Data()));
  if (!csv)
  {
    Error("plot_fit_yields", "Cannot write yield table in %s", output_dir.Data());
    return;
  }
  csv << "pt_low,pt_high,Kshort,Kshort_error,Lambda,Lambda_error,LambdaBar,LambdaBar_error,"
         "LambdaPlusLambdaBar,LambdaPlusLambdaBar_error,LambdaSumOver2Kshort,LambdaSumOver2Kshort_error,"
         "LambdaOverLambdaBar,LambdaOverLambdaBar_error\n";
  csv << std::setprecision(12);

  TGraphErrors ks, lambda, lambda_bar, combined, lambda_over_ks, lambda_over_bar;
  const char *names[] = {"Kshort", "Lambda", "LambdaBar", "LambdaPlusLambdaBar", "LambdaSumOver2Kshort", "LambdaOverLambdaBar"};
  const int colors[] = {kBlue + 1, kAzure + 2, kRed + 1, kBlack, kBlue + 1, kRed + 1};
  TGraphErrors *graphs[] = {&ks, &lambda, &lambda_bar, &combined, &lambda_over_ks, &lambda_over_bar};
  for (int i = 0; i < 6; ++i)
  {
    graphs[i]->SetName(names[i]);
    graphs[i]->SetMarkerStyle(i == 2 || i == 3 ? 24 : 20);
    graphs[i]->SetMarkerColor(colors[i]);
    graphs[i]->SetLineColor(colors[i]);
    graphs[i]->SetLineWidth(2);
  }

  for (const auto &bin : bins)
  {
    const auto k = species_yield(0, bin);
    const auto l = species_yield(1, bin);
    const auto bar = species_yield(2, bin);
    const Yield sum = sum_yields(l, bar);
    const auto lk = yield_ratio(sum, {2 * k.value, 2 * k.error});
    const auto lb = yield_ratio(l, bar);
    add_point(ks, bin, k);
    add_point(lambda, bin, l);
    add_point(lambda_bar, bin, bar);
    add_point(combined, bin, sum);
    add_point(lambda_over_ks, bin, lk);
    add_point(lambda_over_bar, bin, lb);
    csv << bin.low << ',' << bin.high;
    for (const auto &value : {k, l, bar, sum, lk, lb}) csv << ',' << value.value << ',' << value.error;
    csv << '\n';
  }
  if (lambda_over_ks.GetN() == 0 || lambda_over_bar.GetN() == 0)
    Warning("plot_fit_yields", "A ratio has no common pT bins with valid fits and positive denominator");
  TNamed("Kshort_input", ks_file.GetName()).Write();
  TNamed("Lambda_input", lambda_file.GetName()).Write();
  TNamed("jet_pt_group", jet_pt_group).Write();
  TNamed("signal_yield_range", signal_range.Data()).Write();
  if (!control.IsNull()) TNamed("control_region", control.Data()).Write();
  if (subtract_ue) TParameter<double>("ue_area_scale", ue_scale).Write();
  const char *definition = subtract_ue
      ? "Per species and V0 pT bin: raw fitted in-jet yield minus area scale times raw two-PC yield; "
        "ratios use positive denominators and errors assume independent fitted yields"
      : "Raw fitted signal yields; ratios use common pT bin edges; "
        "statistical uncertainties propagated assuming independent fitted yields";
  TNamed("definitions", definition).Write();
  for (auto *graph : graphs) graph->Write();

  const char *yield_title = subtract_ue ? "UE-subtracted signal yield" : "Fitted signal yield";
  draw_yields("kshort_lambda_yields", yield_title, output_dir, xmin, xmax,
              ks, "K_{S}^{0}", &combined, "#Lambda + #bar{#Lambda}");
  draw_yields("lambda_lambdabar_yields", yield_title, output_dir, xmin, xmax,
              lambda, "#Lambda", &lambda_bar, "#bar{#Lambda}");
  draw_yields("lambda_over_2kshort", "(#Lambda+#bar{#Lambda})/(2 K_{S}^{0})", output_dir,
              xmin, xmax, lambda_over_ks, nullptr);
  draw_yields("lambda_over_lambdabar", "#Lambda/#bar{#Lambda}", output_dir,
              xmin, xmax, lambda_over_bar, nullptr);
  Info("plot_fit_yields", "Saved yield comparisons in %s", output_dir.Data());
}
