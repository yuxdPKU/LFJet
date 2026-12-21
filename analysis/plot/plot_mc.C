// Plot weighted Run 28 truth spectra and the conditional V0 corrections.
#include "../include/lfjet_csv.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TROOT.h>
#include <TUUID.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace lfmc_plot
{
using lfmc::Row;
using Path = std::filesystem::path;
using Spectrum = std::map<int, std::pair<double, double>>;
const std::map<std::string, std::string> sample_colors{
    {"MB", "#31648a"}, {"Jet5GeV", "#196e42"}, {"Jet8GeV", "#9059a0"},
    {"Jet12GeV", "#b64928"}, {"Jet20GeV", "#926000"}};
const std::array<std::tuple<std::string, std::string, const char *>, 3> species_labels{{
    {"Kshort", "K_{S}^{0}", "#007a85"}, {"Lambda", "#Lambda", "#c14132"}, {"LambdaBar", "#bar{#Lambda}", "#5248a1"}}};
const std::array<std::pair<std::string, const char *>, 4> metrics{{
    {"acceptance", "Geometric acceptance A/T"}, {"efficiency", "Total efficiency F/T"},
    {"xi_fraction", "#Xi fraction of R + #Xi"}, {"correction", "Correction T / (R + #Xi)"}}};
const std::map<std::string, std::string> jet_labels{
    {"pt5_inf", "jet p_{T} > 5 GeV/c"}, {"pt5_10", "5 < jet p_{T} #leq 10 GeV/c"},
    {"pt10_inf", "jet p_{T} > 10 GeV/c"}};

struct Sample
{
  double weight, low, high;
  bool nominal;
  Spectrum bins;
};

struct Spectra
{
  std::map<std::string, Sample> samples;
  std::vector<std::string> order;
  Spectrum stitched;
  long long input_events = 0;
};

bool compatible_weight(double actual, double expected)
{
  return std::isfinite(actual) && std::isfinite(expected) &&
         std::abs(actual - expected) <= 1e-7 * std::max(std::abs(actual), std::abs(expected));
}

Spectra read_spectra(const Path &input_dir)
{
  Spectra spectra;
  std::vector<std::pair<double, double>> slices;
  for (const auto &row : lfmc::read_csv((input_dir / "weights.csv").string(),
                                       {"sample", "fold", "weight_pb", "low", "high", "nominal"}))
  {
    if (row.at("fold") != "all")
      continue;
    const auto &name = row.at("sample");
    const double weight = lfmc::as_double(row.at("weight_pb"));
    const double low = lfmc::as_double(row.at("low")), high = lfmc::as_double(row.at("high"));
    const auto &flag = row.at("nominal");
    if (flag != "0" && flag != "1")
      throw std::runtime_error("Invalid nominal flag for " + name);
    const bool nominal = flag == "1";
    if (!std::isfinite(weight) || weight <= 0)
      throw std::runtime_error("Invalid event weight for " + name);
    if (nominal && (!(std::isfinite(low) && low >= 0 && std::floor(low) == low && high > low) ||
                    !(high == std::numeric_limits<double>::infinity() || (std::isfinite(high) && std::floor(high) == high))))
      throw std::runtime_error(name + " has a stitching boundary outside the 1 GeV/c bin grid");
    if (!spectra.samples.emplace(name, Sample{weight, low, high, nominal, {}}).second)
      throw std::runtime_error("Duplicate all-fold weight for " + name);
    spectra.order.push_back(name);
    if (const auto events = row.find("events"); events != row.end())
      spectra.input_events += lfmc::as_int(events->second);
    if (nominal)
      slices.emplace_back(low, high);
  }
  if (spectra.samples.empty())
    throw std::runtime_error("weights.csv has no all-fold sample weights");
  std::sort(slices.begin(), slices.end());
  for (std::size_t i = 1; i < slices.size(); ++i)
    if (slices[i - 1].second > slices[i].first)
      throw std::runtime_error("Nominal leading truth jet slices overlap");

  for (const auto &row : lfmc::read_csv((input_dir / "qa.csv").string(),
                                       {"sample", "fold", "quantity", "raw", "sumw", "sumw2"}))
  {
    const auto &quantity = row.at("quantity");
    if (row.at("fold") != "all" || quantity.compare(0, 5, "lead_") != 0)
      continue;
    const int index = lfmc::as_int(quantity.substr(5));
    if (index < 0 || index >= 100)
      continue;
    const auto &name = row.at("sample");
    const auto found = spectra.samples.find(name);
    if (found == spectra.samples.end() || found->second.bins.count(index))
      throw std::runtime_error("Missing weight or duplicate leading jet bin " + std::to_string(index) + " for " + name);
    auto &sample = found->second;
    const double total = lfmc::as_double(row.at("sumw")), variance = lfmc::as_double(row.at("sumw2"));
    const int raw = lfmc::as_int(row.at("raw"));
    if (raw < 0 || !compatible_weight(total, raw * sample.weight) ||
        !compatible_weight(variance, raw * sample.weight * sample.weight))
      throw std::runtime_error("Weighted leading jet counts disagree with weights.csv for " + name + ", bin " +
                               std::to_string(index));
    sample.bins.emplace(index, std::pair<double, double>{total, variance});
    if (sample.nominal && sample.low <= index && index + 1 <= sample.high)
    {
      auto &bin = spectra.stitched[index];
      bin.first += total;
      bin.second += variance;
    }
  }
  return spectra;
}

void caption(double x, double y, const std::string &text, double size, int color = kBlack)
{
  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(size);
  label.SetTextColor(color);
  label.DrawLatex(x, y, text.c_str());
}

TPad &add_panels(TCanvas &canvas, unsigned columns, unsigned rows, const std::string &heading, const std::string &note)
{
  canvas.cd();
  caption(0.06, 0.955, heading, 0.031);
  caption(0.06, 0.025, note, 0.022, kGray + 2);
  const auto name = std::string(canvas.GetName()) + "_panels";
  auto *panels = new TPad(name.c_str(), "", 0.01, 0.058, 0.99, 0.93);
  panels->SetBit(TObject::kCanDelete);
  panels->Draw();
  panels->Divide(columns, rows, 0.007, 0.012);
  return *panels;
}

void axes(TVirtualPad &pad, double xmin, double ymin, double xmax, double ymax, const char *x_title, const char *y_title)
{
  pad.SetLeftMargin(0.16);
  pad.SetRightMargin(0.055);
  pad.SetBottomMargin(0.16);
  pad.SetTopMargin(0.09);
  pad.SetTicks(1, 1);
  auto *frame = pad.DrawFrame(xmin, ymin, xmax, ymax);
  frame->SetStats(false);
  frame->GetXaxis()->SetTitle(x_title);
  frame->GetYaxis()->SetTitle(y_title);
  for (auto *axis : {frame->GetXaxis(), frame->GetYaxis()})
  {
    axis->SetTitleFont(42);
    axis->SetLabelFont(42);
    axis->SetTitleSize(0.047);
    axis->SetLabelSize(0.04);
  }
  frame->GetYaxis()->SetTitleOffset(1.55);
}

struct Point
{
  double x, y, dx, dy;
};

TGraphErrors *draw_graph(const std::vector<Point> &points, int color, int marker)
{
  auto *graph = new TGraphErrors(static_cast<int>(points.size()));
  graph->SetBit(TObject::kCanDelete);
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    const auto &point = points[i];
    graph->SetPoint(i, point.x, point.y);
    graph->SetPointError(i, point.dx, point.dy);
  }
  graph->SetMarkerColor(color);
  graph->SetLineColor(color);
  graph->SetMarkerStyle(marker);
  graph->SetMarkerSize(0.85);
  graph->SetLineWidth(2);
  graph->Draw("P SAME");
  return graph;
}

void save_png(TCanvas &canvas, const Path &output)
{
  const TUUID uuid;
  const auto draft = output.parent_path() / (output.stem().string() + "-" + uuid.AsString() + ".png");
  try
  {
    canvas.SaveAs(draft.c_str());
    if (!std::filesystem::is_regular_file(draft) || std::filesystem::file_size(draft) == 0)
      throw std::runtime_error("Could not write plot " + output.string());
    std::filesystem::rename(draft, output);
  }
  catch (...)
  {
    std::error_code ignored;
    std::filesystem::remove(draft, ignored);
    throw;
  }
}

using SpectralSeries = std::vector<std::pair<std::string, const Spectrum *>>;

void plot_spectra_panel(TVirtualPad &pad, const SpectralSeries &series, const std::string &heading, double xmax)
{
  double minimum = std::numeric_limits<double>::infinity(), maximum = 0;
  for (const auto &[name, bins] : series)
    for (const auto &[index, weight] : *bins)
      if (weight.first > 0)
      {
        minimum = std::min(minimum, weight.first);
        maximum = std::max(maximum, weight.first);
      }
  pad.SetLogy(maximum > 0);
  axes(pad, 0, maximum > 0 ? minimum / 3 : 0, xmax, maximum > 0 ? maximum * 5 : 1,
       "Leading R=0.4 truth jet p_{T} (GeV/c)", "Weighted cross section (pb per bin)");
  caption(0.19, 0.93, heading, 0.042);
  if (maximum <= 0)
  {
    caption(0.29, 0.52, "No populated bins", 0.043);
    return;
  }

  auto *legend = new TLegend(0.52, 0.55, 0.92, 0.89);
  legend->SetBit(TObject::kCanDelete);
  legend->SetBorderSize(0);
  legend->SetTextSize(0.033);
  legend->SetFillStyle(0);
  for (std::size_t i = 0; i < series.size(); ++i)
  {
    const auto &[name, bins] = series[i];
    std::vector<Point> points;
    for (const auto &[index, weight] : *bins)
      if (weight.first > 0)
        points.push_back({index + 0.5, weight.first, 0.5, std::sqrt(weight.second)});
    if (points.empty())
      continue;
    const auto color = sample_colors.find(name);
    auto *graph = draw_graph(points, TColor::GetColor(color == sample_colors.end() ? "#1d2733" : color->second.c_str()),
                             20 + i % 5);
    legend->AddEntry(graph, name == "Jet8GeV" ? "Jet8GeV (QA only)" : name.c_str(), "lep");
  }
  legend->Draw();
}

void plot_spectra(const Spectra &spectra, const std::string &heading, bool jet8_only, const Path &output)
{
  SpectralSeries inputs;
  double xmax = 12;
  for (const auto &sample : spectra.order)
  {
    const auto &bins = spectra.samples.at(sample).bins;
    inputs.emplace_back(sample, &bins);
    for (const auto &[index, weight] : bins)
      if (weight.first > 0)
        xmax = std::max(xmax, std::min(100.0, index + 2.0));
  }
  TCanvas canvas("lead_truth_jet", "", jet8_only ? 760 : 1230, 585);
  auto &panels = add_panels(canvas, jet8_only ? 1 : 2, 1, heading,
      "1 GeV/c bins    |    Bars: #sqrt{#Sigma w^{2}}    |    0 bin includes events without a truth jet    |    Overflow at 100 GeV/c excluded");
  plot_spectra_panel(*panels.cd(1), inputs,
                     jet8_only ? "Jet8 weighted truth spectrum" : "Individual samples before stitching", xmax);
  if (!jet8_only)
    plot_spectra_panel(*panels.cd(2), {{"Sliced total", &spectra.stitched}}, "Sum in configured nominal truth slices", xmax);
  save_png(canvas, output);
}

using CorrectionPoints = std::map<std::tuple<std::string, std::string, std::string>, std::vector<Point>>;

CorrectionPoints correction_points(const std::vector<Row> &rows, const std::string &sample, const std::string &jet,
                                   const std::vector<std::string> &regions)
{
  CorrectionPoints points;
  for (const auto &row : rows)
  {
    const auto &species = row.at("species"), &region = row.at("region");
    if (row.at("sample") != sample || row.at("fold") != "all" || row.at("jet") != jet ||
        std::none_of(species_labels.begin(), species_labels.end(), [&](const auto &labels) { return std::get<0>(labels) == species; }) ||
        std::find(regions.begin(), regions.end(), region) == regions.end())
      continue;
    const double low = lfmc::as_double(row.at("low")), high = lfmc::as_double(row.at("high"));
    if (!std::isfinite(low) || !std::isfinite(high) || low >= high)
      throw std::runtime_error("Bad V0 pT bin for " + species + "/" + region);
    for (const auto &[metric, title] : metrics)
    {
      const double value = lfmc::as_double(row.at(metric));
      if (std::isfinite(value))
        points[{metric, species, region}].push_back({(low + high) / 2, value, (high - low) / 2, 0});
    }
  }
  for (auto &[key, series] : points)
    std::sort(series.begin(), series.end(), [](const Point &a, const Point &b) { return a.x < b.x; });
  return points;
}

void plot_corrections(const CorrectionPoints &points, const std::vector<std::string> &regions,
                      const std::string &heading, double low, double high, const Path &output)
{
  TCanvas canvas(output.stem().c_str(), "", 1200, 900);
  auto &panels = add_panels(canvas, 2, 2, heading,
      "Conditional on recorded target decays    |    Bars show p_{T} bin widths    |    MC uncertainties and JC/PC correlations are not shown");
  constexpr std::array<int, 3> filled{20, 21, 22}, open{24, 25, 26};
  for (std::size_t panel = 0; panel < metrics.size(); ++panel)
  {
    const auto &[metric, title] = metrics[panel];
    auto &pad = *panels.cd(panel + 1);
    double maximum = 0;
    for (const auto &[key, series] : points)
      if (std::get<0>(key) == metric)
        for (const auto &point : series)
          maximum = std::max(maximum, point.y);
    axes(pad, low, 0, high, std::max(1.1, maximum * 1.35), "V^{0} p_{T} (GeV/c)", title);
    auto *legend = new TLegend(0.57, 0.68, 0.93, 0.90);
    legend->SetNColumns(regions.size());
    legend->SetBorderSize(0);
    legend->SetTextSize(0.035);
    legend->SetFillStyle(0);
    for (std::size_t i = 0; i < species_labels.size(); ++i)
    {
      const auto &[species, label, color] = species_labels[i];
      for (const auto &region : regions)
      {
        const auto found = points.find({metric, species, region});
        if (found == points.end())
          continue;
        auto *graph = draw_graph(found->second, TColor::GetColor(color), region == "PC" ? open[i] : filled[i]);
        const auto entry = region == "Inclusive" ? label : label + " " + region;
        legend->AddEntry(graph, entry.c_str(), "p");
      }
    }
    if (legend->GetNRows())
    {
      legend->SetBit(TObject::kCanDelete);
      legend->Draw();
    }
    else
    {
      delete legend;
      caption(0.30, 0.50, "No defined bins in this selection", 0.039);
    }
  }
  save_png(canvas, output);
}

struct BatchPlots
{
  const bool previous = gROOT->IsBatch();
  BatchPlots() { gROOT->SetBatch(true); }
  ~BatchPlots() { gROOT->SetBatch(previous); }
};
}  // namespace lfmc_plot

void plot_mc(const char *input_dir, const char *output_dir, const char *jet_group = "pt5_inf")
{
  using namespace lfmc_plot;
  if (!input_dir || !output_dir || !jet_group || !*input_dir || !*output_dir)
    throw std::runtime_error("Missing plot_mc input or output directory");
  const std::string jet(jet_group);
  const auto jet_label = jet_labels.find(jet);
  if (jet_label == jet_labels.end())
    throw std::runtime_error("Invalid jet group " + jet);
  const Path input(input_dir), output(output_dir);
  const auto spectra = read_spectra(input);
  std::vector<std::string> required{"sample", "fold", "jet", "region", "species", "low", "high"};
  for (const auto &[metric, title] : metrics)
    required.push_back(metric);
  const auto rows = lfmc::read_csv((input / "bins.csv").string(), required);
  std::set<std::string> names;
  for (const auto &row : rows)
    if (row.at("fold") == "all")
      names.insert(row.at("sample"));
  const bool jet8_only = names == std::set<std::string>{"Jet8GeV"} &&
                         spectra.samples.size() == 1 && spectra.samples.count("Jet8GeV");
  const std::string sample = names.count("nominal") ? "nominal" : (jet8_only ? "Jet8GeV" : "preview");
  if (!names.count(sample))
    throw std::runtime_error("bins.csv has no nominal/all or preview/all group, or standalone Jet8 sample");

  double low = std::numeric_limits<double>::infinity(), high = -low;
  for (const auto &row : rows)
    if (row.at("sample") == sample)
    {
      const double start = lfmc::as_double(row.at("low")), end = lfmc::as_double(row.at("high"));
      if (!std::isfinite(start) || !std::isfinite(end) || start >= end)
        throw std::runtime_error("bins.csv contains an invalid V0 pT interval");
      low = std::min(low, start);
      high = std::max(high, end);
    }

  const std::vector<std::string> regions{"JC", "PC"};
  const auto points = correction_points(rows, sample, jet, regions);
  const auto inclusive = points.empty() ? correction_points(rows, sample, "all", {"Inclusive"}) : CorrectionPoints{};
  const BatchPlots batch;
  std::filesystem::create_directories(output);
  std::string heading = "MDC2 Run 28 pp  |  ";
  heading += jet8_only ? "Jet8 validation only" : (sample == "nominal" ? "Nominal" : "Partial preview (QA only)");
  if (spectra.input_events > 0)
    heading += "  |  " + std::to_string(spectra.input_events) + " input events";
  plot_spectra(spectra, heading, jet8_only, output / "leading_truth_jet.png");
  plot_corrections(points, regions, heading + "  |  " + jet_label->second, low, high, output / "v0_corrections.png");
  if (!inclusive.empty())
    plot_corrections(inclusive, {"Inclusive"}, heading + "  |  Inclusive diagnostic", low, high,
                     output / "v0_corrections_inclusive.png");
  std::cout << "Wrote Run 28 MC QA plots to " << output << ".\n";
}
