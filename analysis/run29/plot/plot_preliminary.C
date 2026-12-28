#include "../../style/MC29Style.h"
#include "../include/PairEfficiency.h"
// Preliminary Run 29 efficiency, closure, and data correction plots.
#include "../include/lfjet_csv.h"
#include "../include/v0_candidate_categories.h"

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace lfjet_pre_plot
{
using lfmc::Row;
using Path = std::filesystem::path;
using Rows = std::vector<Row>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

struct Style
{
  const char *key;
  const char *label;
  const char *color;
  int marker;
};
const std::array<Style, 3> species{{
    {"Kshort", "K_{S}^{0}", "#00747b", 20},
    {"Lambda", "#Lambda", "#b13525", 21},
    {"LambdaBar", "#bar{#Lambda}", "#493ba3", 22}}};
const std::array<Style, 2> ratios{{
    {"LambdaSumOver2Kshort", "(#Lambda + #bar{#Lambda}) / (2K_{S}^{0})", "#00747b", 20},
    {"LambdaOverLambdaBar", "#Lambda / #bar{#Lambda}", "#b13525", 21}}};
const Style lambda_sum{"LambdaPlusLambdaBar", "#Lambda + #bar{#Lambda}", "#936000", 23};
const std::array<Style, 4> stages{{
    {"raw_", "Raw JC", "#414956", 24},
    {"primary_", "Primary efficiency corrected", "#00747b", 20},
    {"feed_down_", "#Xi feed-down corrected", "#b13525", 21},
    {"ue_subtracted_", "JC #minus PC / 2", "#493ba3", 22}}};
const std::array<std::string, 3> jets{{"pt5_inf", "pt5_10", "pt10_inf"}};
const std::array<std::string, 4> cones{{"JC", "PC+", "PC-", "PC"}};
const std::array<std::string, 3> closure_cones{{"JC", "PC", "JC-PC/2"}};
const auto &pt_edges = lambda_ks_jet::v0_pt_edges;
constexpr int npt = int(lambda_ks_jet::v0_pt_edges.size()) - 1;

std::string cell(const Row &row, const std::string &key)
{
  const auto value = row.find(key);
  return value == row.end() ? "" : value->second;
}

double number(const Row &row, const std::string &key)
{
  const auto value = row.find(key);
  return value == row.end() || value->second.empty() ? missing : lfmc::as_double(value->second);
}

double sum(const Row &row, const std::vector<std::string> &terms, const std::string &prefix = "")
{
  double result = 0.;
  for (const auto &term : terms) result += number(row, prefix + term);
  return result;
}

std::string jet_label(const std::string &jet)
{
  if (jet == "pt5_inf") return "Jet p_{T} > 5 GeV";
  if (jet == "pt5_10") return "5 < jet p_{T} #leq 10 GeV";
  if (jet == "pt10_inf") return "Jet p_{T} > 10 GeV";
  return "Inclusive V^{0}";
}

std::string region_label(const std::string &region)
{
  if (region == "PC") return "PC pooled";
  if (region == "JC-UE" || region == "JC-PC/2") return "JC #minus PC / 2";
  return region;
}

struct Point
{
  double x, dx, y, lower, upper;
};

struct Series
{
  Style style;
  std::vector<Point> points;
};

struct Panel
{
  std::string title;
  std::vector<Series> series;
};

struct Metric
{
  std::string value;
  std::vector<std::string> numerator;
  std::vector<std::string> denominator;
};

Point bin_point(const Row &row, const std::string &lo_key, const std::string &hi_key, double y,
                double lower = 0, double upper = 0)
{
  const double lo = number(row, lo_key), hi = number(row, hi_key);
  if (!std::isfinite(lo) || !std::isfinite(hi) || lo >= hi)
    throw std::runtime_error("Invalid plotted V0 pT interval");
  return {(lo + hi) / 2., (hi - lo) / 2., y, lower, upper};
}

void add_metric(Series &series, const Row &row, const Metric &metric)
{
  const double den = sum(row, metric.denominator);
  if (!std::isfinite(den) || den <= 0.) return;
  const double p = metric.value.empty() ? sum(row, metric.numerator) / den : number(row, metric.value);
  if (!std::isfinite(p)) return;
  if (metric.value=="acceptance" && lfmcplot::contained(row.at("region")))
  {
    if (number(row,"A")!=den || p!=1.) throw std::runtime_error("Contained cones must satisfy A=T");
    series.points.push_back(bin_point(row,"low","high",1.,0.,0.));
    return;
  }
  if (metric.value=="tracking")
  {
    const double pair=number(row,"Pair");
    const double err=lfmcplot::pair_over_acceptance_error(pair,den,number(row,"sumw2_Pair"),number(row,"sumw2_A"));
    if (std::abs(pair/den-p)>1.e-9*std::max(1.,p))
      throw std::runtime_error("Pair/A mismatch. Update the MC summary table.");
    series.points.push_back(bin_point(row,"low","high",p,err,err));
    return;
  }
  if (p < -1e-9 || p > 1 + 1e-9)
    throw std::runtime_error("Fraction outside [0, 1] in " + metric.value);
  const double variance = sum(row, metric.denominator, "sumw2_");
  double low = 0., high = 0.;
  if (std::isfinite(variance) && variance > 0.)
  {
    // z=1 Wilson interval using the effective weighted denominator count.
    const double n = den * den / variance;
    const double bounded = std::clamp(p, 0., 1.);
    const double center = (n * bounded + .5) / (n + 1.);
    const double half = std::sqrt(n * bounded * (1. - bounded) + .25) / (n + 1.);
    low = std::max(0., bounded - std::max(0., center - half));
    high = std::max(0., std::min(1., center + half) - bounded);
  }
  series.points.push_back(bin_point(row, "low", "high", std::clamp(p, 0., 1.), low, high));
}

void add_value(Series &series, const Row &row, const std::string &field,
               const std::string &error = "", bool data = false, double scale = 1.)
{
  const double y = number(row, field);
  if (!std::isfinite(y)) return;
  const double dy = number(row, error) * std::abs(scale);
  const double valid_error = std::isfinite(dy) && dy >= 0 ? dy : 0.;
  series.points.push_back(bin_point(row, data ? "pt_low" : "low", data ? "pt_high" : "high",
                                    y, valid_error, valid_error));
}

void label(double x, double y, const std::string &text, double size, int color = kBlack, int font = 42)
{
  TLatex item;
  item.SetNDC();
  item.SetTextColor(color);
  item.SetTextFont(font);
  item.SetTextSize(size);
  item.DrawLatex(x, y, text.c_str());
}

TPad &layout(TCanvas &canvas, int columns, int rows, const std::string &title, const std::string &footnote)
{
  canvas.cd();
  const bool data=title.find("data")!=std::string::npos || title.find("Data")!=std::string::npos;
  lfmcplot::mark(.04,.967,.029,!data);
  lfmcplot::label(.956,.949,title,.028,32);
  label(.047, .023, footnote, .018, kGray + 2);
  auto *grid = new TPad((std::string(canvas.GetName()) + "_grid").c_str(), "", .018, .053, .986, .891);
  grid->SetBit(TObject::kCanDelete);
  grid->Draw();
  grid->Divide(columns, rows, .01, .02);
  return *grid;
}

void save(TCanvas &canvas, const Path &base)
{
  std::filesystem::create_directories(base.parent_path());
  lfmcplot::finish(canvas);
  for (const auto *extension : {".png", ".pdf", ".root"})
  {
    const auto file = base.string() + extension;
    canvas.SaveAs(file.c_str());
    if (!std::filesystem::is_regular_file(file) || std::filesystem::file_size(file) == 0)
      throw std::runtime_error("Could not write " + file);
  }
}

TGraphAsymmErrors &draw_series(const Series &series)
{
  const int color = TColor::GetColor(series.style.color);
  auto *graph = new TGraphAsymmErrors(static_cast<int>(series.points.size()));
  graph->SetName(series.style.key);
  graph->SetTitle(series.style.label);
  graph->SetMarkerStyle(series.style.marker);
  graph->SetMarkerSize(1.03);
  graph->SetMarkerColor(color);
  graph->SetLineColor(color);
  graph->SetLineWidth(2);
  graph->SetBit(TObject::kCanDelete);
  for (int i = 0; i < graph->GetN(); ++i)
  {
    const auto &p = series.points.at(i);
    graph->SetPoint(i, p.x, p.y);
    graph->SetPointError(i, p.dx, p.dx, p.lower, p.upper);
  }
  graph->Draw("PZ SAME");
  return *graph;
}

enum class Axis { Fraction, Count, Relative, Ratio };

void draw_panel(TVirtualPad &pad, const Panel &panel, const char *y_title, Axis mode, bool single=false)
{
  pad.SetLeftMargin(.17);
  pad.SetRightMargin(.05);
  pad.SetTopMargin(single ? .06 : .13);
  pad.SetBottomMargin(.17);
  pad.SetTicks(1,1);
  double lo = 0., hi = mode == Axis::Relative ? 1. : 0.;
  for (const auto &series : panel.series)
    for (const auto &p : series.points)
    {
      lo = std::min(lo, p.y - p.lower);
      hi = std::max(hi, p.y + p.upper);
    }
  const double span = std::max(1e-9, hi - lo);
  const double ymax = mode == Axis::Fraction ? std::max(1.28,hi+.35*span) : hi + .32 * (span > 1e-8 ? span : 1.);
  const double ymin = lo < 0 ? lo - .06 * span : 0.;
  auto *frame = pad.DrawFrame(pt_edges.front(), ymin, pt_edges.back(), single ? std::max(ymax,hi+.61*span) : ymax);
  frame->SetStats(false);
  frame->GetXaxis()->SetTitle("V^{0} p_{T} [GeV]");
  frame->GetYaxis()->SetTitle(y_title);
  for (auto *axis : {frame->GetXaxis(), frame->GetYaxis()})
  {
    axis->SetTitleFont(42);
    axis->SetLabelFont(42);
    axis->SetTitleSize(.052);
    axis->SetLabelSize(.043);
  }
  frame->GetYaxis()->SetTitleOffset(1.38);
  frame->GetYaxis()->SetMaxDigits(3);
  if(single){
    frame->GetXaxis()->SetTitleSize(.043);
    frame->GetXaxis()->SetTitleOffset(1.08);
    frame->GetXaxis()->CenterTitle();
  } else label(.17, .924, panel.title, .045, kBlack, 42);
  if (mode == Axis::Relative && ymin <= 1. && ymax >= 1.)
  {
    auto *line = new TLine(pt_edges.front(), 1., pt_edges.back(), 1.);
    line->SetLineStyle(2);
    line->SetLineColor(kGray + 1);
    line->SetBit(TObject::kCanDelete);
    line->Draw();
  }

  int shown = 0;
  auto *legend = single ? new TLegend(.577,.777,.939,.916) : new TLegend(.19,.74,.935,.866);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(.036);
  legend->SetNColumns(single ? 2 : (panel.series.size() > 3 ? 2 : 3));
  for (const auto &series : panel.series)
    if (!series.points.empty())
    {
      ++shown;
      auto &graph = draw_series(series);
      legend->AddEntry(&graph, series.style.label, "p");
    }
  if (shown)
  {
    legend->SetBit(TObject::kCanDelete);
    legend->Draw();
  }
  else
  {
    delete legend;
    label(.26, .48, "No supported bins", .05, kGray + 2);
  }
}

void draw_panels(const std::vector<Panel> &panels, int columns, const char *y_title, Axis mode,
                 const std::string &title, const std::string &footnote, const Path &base)
{
  const int rows = (static_cast<int>(panels.size()) + columns - 1) / columns;
  const auto name = base.parent_path().filename().string() + "_" + base.stem().string();
  TCanvas canvas(name.c_str(), "", columns == 1 ? 900 : (columns == 2 ? 1320 : 1520),
                 rows == 1 ? 570 : (rows == 2 ? 895 : 1200));
  if (panels.size()==1 && mode==Axis::Fraction)
  {
    canvas.SetCanvasSize(1120,820);
    draw_panel(canvas,panels.front(),y_title,mode,true);
    lfmcplot::mark(.195,.889,.038);
    lfmcplot::label(.195,.775,title,.034);
    lfmcplot::label(.195,.72,"Run 29, |z| #leq 10 cm, all truth #eta in T",.029);
    lfmcplot::label(.17,.019,footnote,.023);
    save(canvas,base);
    return;
  }
  auto &grid = layout(canvas, columns, rows, title, footnote);
  for (std::size_t i = 0; i < panels.size(); ++i)
    draw_panel(*grid.cd(i + 1), panels[i], y_title, mode);
  save(canvas, base);
}

using Group = std::tuple<std::string, std::string, std::string>;
using Index = std::map<Group, Rows>;

Index index_rows(const Rows &rows, const std::string &sample, const std::string &fold)
{
  Index bins;
  for (const auto &row : rows)
    if (cell(row, "sample") == sample && cell(row, "fold") == fold)
      bins[{row.at("species"), row.at("region"), row.at("jet")}].push_back(row);
  return bins;
}

const Rows &lookup(const Index &index, const std::string &species, const std::string &region, const std::string &jet)
{
  static const Rows empty;
  const auto group = index.find({species, region, jet});
  return group == index.end() ? empty : group->second;
}

constexpr auto mc_note = "Weighted Run 29 MC  #bullet  68% effective-count Wilson intervals  #bullet  No marker for undefined bins";
constexpr auto closure_note = "Run 29 MC test fold  #bullet  Corrections from the train fold  #bullet  Empty and invalid bins omitted";
constexpr auto fit_note = "Run 29 MC test fold  #bullet  Fit-only errors where available  #bullet  Empty and invalid bins omitted";
constexpr auto data_note = "Run 29 MC corrections  #bullet  Fit-only statistical errors  #bullet  Undefined bins omitted";

void plot_efficiency(const Index &index, const Metric &metric, const char *y_title, const Path &out)
{
  for (const std::string &jet : {"pt5_inf", "pt5_10", "pt10_inf", "all"})
  {
    std::vector<Panel> panels;
    const auto add_cone = [&](const std::string &region) {
      Panel panel{region_label(region), {}};
      for (const auto &s : species)
      {
        Series series{s, {}};
        for (const auto &row : lookup(index, s.key, region, jet)) add_metric(series, row, metric);
        panel.series.push_back(std::move(series));
      }
      panels.push_back(std::move(panel));
    };
    if (jet == "all") add_cone("Inclusive");
    else for (const auto &region : cones) add_cone(region);
    draw_panels(panels, jet == "all" ? 1 : 2, y_title, Axis::Fraction, std::string(y_title) + "  |  " + jet_label(jet),
                metric.value=="tracking" ? "Pair/A with covariance. A: |#eta_{V^{0}}| < 1.1, no daughter #eta cut." :
                metric.value=="acceptance" ? "A: |#eta_{V^{0}}| < 1.1, no daughter #eta cut. JC and PC contained by geometry." :
                "A: |#eta_{V^{0}}| < 1.1, no daughter #eta cut. Weighted 68% Wilson intervals.",
                out / (jet == "all" ? "inclusive" : jet));
  }
}

void plot_feed_down(const Index &index, const Path &out)
{
  const std::array<Style, 4> origins{{
      {"truth_charged", "Truth #Xi^{#pm}", "#00747b", 24}, {"truth_neutral", "Truth #Xi^{0}", "#493ba3", 25},
      {"reco_charged", "Reco #Xi^{#pm}", "#00747b", 20}, {"reco_neutral", "Reco #Xi^{0}", "#493ba3", 21}}};
  const std::array<Metric, 4> metrics{{
      {"", {"T_XiCharged"}, {"T","T_XiCharged","T_XiNeutral"}},
      {"", {"T_XiNeutral"}, {"T","T_XiCharged","T_XiNeutral"}},
      {"", {"XiCharged"}, {"R","XiCharged","XiNeutral"}},
      {"", {"XiNeutral"}, {"R","XiCharged","XiNeutral"}}}};
  for (int s = 1; s < 3; ++s)
    for (const std::string &jet : {"pt5_inf", "pt5_10", "pt10_inf", "all"})
    {
      std::vector<Panel> panels;
      const auto add_cone = [&](const std::string &region) {
        Panel panel{region_label(region), {}};
        for (std::size_t i = 0; i < origins.size(); ++i)
        {
          Series series{origins[i], {}};
          for (const auto &row : lookup(index, species[s].key, region, jet)) add_metric(series, row, metrics[i]);
          panel.series.push_back(std::move(series));
        }
        panels.push_back(std::move(panel));
      };
      if (jet == "all") add_cone("Inclusive");
      else for (const auto &cone : cones) add_cone(cone);
      draw_panels(panels, jet == "all" ? 1 : 2, "#Xi fraction of primary + #Xi", Axis::Fraction,
                  std::string(species[s].label) + " feed-down  |  " + jet_label(jet), mc_note,
                  out / (std::string(species[s].key) + "_" + (jet == "all" ? "inclusive" : jet)));
    }
}

struct Migration
{
  // Per truth jet interval, maintain unique exclusive cones and destination losses.
  std::array<std::array<double, 7>, 4> cone{};
  std::array<std::array<double, 2>, 2> jet{};
  std::array<std::array<std::array<double, npt + 1>, npt>, 2> momentum{};
};
using Response = std::map<Group, Migration>;
const std::array<std::string, 4> truth_regions{{"JC", "PC+", "PC-", "out"}};
const std::array<std::string, 7> reco_regions{{"JC", "PC+", "PC-", "out", "lost", "Other jet bin", "Outside p_{T}"}};

template <std::size_t N>
int position(const std::string &label, const std::array<std::string, N> &keys)
{
  const auto value = std::find(keys.begin(), keys.end(), label);
  return value == keys.end() ? -1 : static_cast<int>(value - keys.begin());
}

Response read_response(const Path &path, const std::string &sample)
{
  const lfmc::Fields names{"sample", "fold", "species", "origin", "truth_region", "truth_jet",
                           "truth_bin", "reco_region", "reco_jet", "reco_bin", "sumw", "sumw2", "raw"};
  std::ifstream in(path);
  lfmc::Fields fields;
  if (!in || !lfmc::read_record(in, fields) || fields != names)
    throw std::runtime_error("Missing or incompatible response header in " + path.string());
  Response response;
  while (lfmc::read_record(in, fields))
  {
    if (fields.size() != names.size()) throw std::runtime_error("Invalid response row in " + path.string());
    if (fields[0] != sample || fields[1] != "all" || fields[3] != "Primary") continue;
    const int tc = position(fields[4], truth_regions), rc = position(fields[7], reco_regions);
    const int tj = position(fields[5], jets) - 1, rj = position(fields[8], jets) - 1;
    const int tp = lfmc::as_int(fields[6]), rp = lfmc::as_int(fields[9]);
    const double weight = lfmc::as_double(fields[10]);
    if (tc < 0 || rc < 0 || !std::isfinite(weight) || weight < 0 || tp >= npt || rp >= npt)
      throw std::runtime_error("Invalid response bin in " + path.string());
    const bool truth_selected = tc < 3 && tj >= 0 && tp >= 0;
    const bool reco_selected = rc < 3 && rj >= 0 && rp >= 0;
    if (!truth_selected && !reco_selected) continue;
    // Use the reco jet interval only for feed-in with no selected truth V0.
    for (const auto &jet : {jets[0], jets.at((truth_selected ? tj : rj) + 1)})
    {
      auto &matrix = response[{fields[2], jet, "Primary"}];
      const bool same_jet = jet == jets[0] || tj == rj;
      int dest = rc;
      if (rc < 3 && !reco_selected) dest = 6;
      if (truth_selected && reco_selected && !same_jet) dest = 5;
      matrix.cone[truth_selected ? tc : 3][dest] += weight;
      if (truth_selected && reco_selected) matrix.jet[tj][rj] += weight;
      if (truth_selected)
      {
        const bool stays = reco_selected && same_jet && ((tc == 0) == (rc == 0));
        matrix.momentum[tc == 0 ? 0 : 1][tp][stays ? rp : npt] += weight;
      }
    }
  }
  return response;
}

template <std::size_t NX, std::size_t NY>
void heatmap(TVirtualPad &pad, const std::array<std::array<double, NY>, NX> &counts,
             const std::array<std::string, NX> &xlabels, const std::array<std::string, NY> &ylabels,
             const std::string &title, const char *x_title, const char *y_title)
{
  pad.SetLeftMargin(.18);
  pad.SetRightMargin(.184);
  pad.SetBottomMargin(.21);
  pad.SetTopMargin(.12);
  pad.SetTicks(1,1);
  auto *matrix = new TH2D((std::string(pad.GetName()) + "_matrix").c_str(), "", NX, 0, NX, NY, 0, NY);
  matrix->SetDirectory(nullptr);
  matrix->SetBit(TObject::kCanDelete);
  matrix->SetStats(false);
  matrix->SetMinimum(0.);
  matrix->SetMaximum(100.);
  matrix->SetMarkerSize(.91);
  matrix->SetMarkerColor(kBlack);
  matrix->GetXaxis()->SetTitle(x_title);
  matrix->GetYaxis()->SetTitle(y_title);
  matrix->GetZaxis()->SetTitle("%");
  for (auto *axis : {matrix->GetXaxis(), matrix->GetYaxis(), matrix->GetZaxis()})
  {
    axis->SetLabelFont(42);
    axis->SetLabelSize(.05);
    axis->SetTitleSize(.052);
    axis->SetTitleFont(42);
  }
  matrix->GetXaxis()->SetTitleOffset(1.55);
  matrix->GetYaxis()->SetTitleOffset(1.45);
  std::array<double, NX> totals{};
  for (std::size_t x = 0; x < NX; ++x)
  {
    for (const auto amount : counts[x]) totals[x] += amount;
    matrix->GetXaxis()->SetBinLabel(x + 1, xlabels[x].c_str());
    if (totals[x] <= 0) continue;
    for (std::size_t y = 0; y < NY; ++y)
      matrix->SetBinContent(x + 1, y + 1, 100 * counts[x][y] / totals[x]);
  }
  for (std::size_t y = 0; y < NY; ++y) matrix->GetYaxis()->SetBinLabel(y + 1, ylabels[y].c_str());
  matrix->Draw("COLZ");
  TLatex text;
  text.SetTextFont(42);
  text.SetTextSize(.035);
  text.SetTextAlign(22);
  for (std::size_t x = 0; x < NX; ++x)
    if (totals[x] <= 0.)
    {
      auto *empty = new TBox(x, 0, x + 1, NY);
      empty->SetFillColor(kGray);
      empty->SetFillStyle(3004);
      empty->SetBit(TObject::kCanDelete);
      empty->Draw();
    }
    else
      for (std::size_t y = 0; y < NY; ++y)
        if (counts[x][y] > 0.)
        {
          const double percent = 100 * counts[x][y] / totals[x];
          text.SetTextColor(percent < 48. ? kWhite : kBlack);
          text.DrawLatex(x + .5, y + .5, Form("%.1f", percent));
        }
  label(.18, .927, title, .047, kBlack, 62);
}

void plot_response(const Response &response, const Path &out)
{
  const std::array<std::string, 2> jet_bins{{"5#minus10", ">10"}};
  std::array<std::string, npt> pt{};
  std::array<std::string, npt + 1> reco_pt{};
  for (int i = 0; i < npt; ++i)
    pt[i] = reco_pt[i] = Form("%.1f#minus%.1f", pt_edges[i], pt_edges[i + 1]);
  reco_pt[npt] = "Outside";
  const Migration empty;
  for (const auto &s : species)
    for (const auto &jet : jets)
    {
      const auto found = response.find({s.key, jet, "Primary"});
      const auto &data = found == response.end() ? empty : found->second;
      const auto name = std::string(s.key) + "_" + jet;
      TCanvas canvas(("response_" + name).c_str(), "", 1370, 970);
      auto &grid = layout(canvas, 2, 2, std::string(s.label) + " primary V^{0} response  |  " + jet_label(jet),
                          "Run 29 MC  #bullet  Percent per truth column  #bullet  Hatched columns have no support  #bullet  Outside includes losses or migrations");
      heatmap(*grid.cd(1), data.cone, truth_regions, reco_regions, "Cone migration and loss", "Truth cone", "Reco outcome");
      heatmap(*grid.cd(2), data.jet, jet_bins, jet_bins, "Jet-bin migration among selected pairs",
              "Truth jet p_{T} [GeV]", "Reco jet p_{T} [GeV]");
      heatmap(*grid.cd(3), data.momentum[0], pt, reco_pt, "JC p_{T} migration", "Truth V^{0} p_{T} [GeV]", "Reco V^{0} p_{T} [GeV]");
      heatmap(*grid.cd(4), data.momentum[1], pt, reco_pt, "Pooled PC p_{T} migration", "Truth V^{0} p_{T} [GeV]", "Reco V^{0} p_{T} [GeV]");
      save(canvas, out / name);
    }
}

const std::array<const char *, 2> closure_ratio{{"LambdaSum_over_2Ks", "Lambda_over_LambdaBar"}};

void plot_closures(const Index &index, const Path &out, bool fit)
{
  if (index.empty()) return;
  const auto &note = fit ? fit_note : closure_note;
  const auto &prefix = fit ? "mass_fit_" : "matched_counts_";
  const std::array<std::string, 5> fit_regions{{"JC", "PC+", "PC-", "PC", fit ? "JC-PC/2" : "JC-UE"}};
  for (const auto &jet : jets)
  {
    std::vector<Panel> panels;
    for (const auto &region : fit_regions)
    {
      if (fit && (region == "PC+" || region == "PC-")) continue;
      Panel panel{region_label(region), {}};
      for (const auto &s : species)
      {
        Series series{s, {}};
        for (const auto &row : lookup(index, s.key, region, jet))
        {
          if (cell(row, fit ? "closure_status" : "status") != "ok") continue;
          const double correction = number(row, "correction"), truth = number(row, "T");
          add_value(series, row, fit ? "corrected_over_T" : "closure",
                    fit ? "signal_err" : "", false, correction / truth);
        }
        panel.series.push_back(std::move(series));
      }
      panels.push_back(std::move(panel));
    }
    Panel panel{"JC #minus PC / 2  |  Ratio closure", {}};
    for (std::size_t i = 0; i < ratios.size(); ++i)
    {
      Series series{ratios[i], {}};
      for (const auto &row : lookup(index, closure_ratio[i], fit_regions.back(), jet))
        if (cell(row, fit ? "closure_status" : "status") == "ok")
          add_value(series, row, fit ? "corrected_over_T" : "closure");
      panel.series.push_back(std::move(series));
    }
    panels.push_back(std::move(panel));
    draw_panels(panels, fit ? 2 : 3, "Corrected / truth", Axis::Relative,
                std::string(fit ? "Mass-fit closure  |  " : "Matched-count closure  |  ") + jet_label(jet),
                note, out / (prefix + jet));

    if (!fit) continue;
    std::vector<Panel> matched;
    for (const auto &region : closure_cones)
    {
      Panel fit_to_matched{region_label(region), {}};
      for (const auto &s : species)
      {
        Series series{s, {}};
        for (const auto &row : lookup(index, s.key, region, jet))
          if (cell(row, "fit_state") == "ok")
            add_value(series, row, "signal_over_R_plus_Xi", "signal_err", false,
                      1. / number(row, "R_plus_Xi"));
        fit_to_matched.series.push_back(std::move(series));
      }
      matched.push_back(std::move(fit_to_matched));
    }
    draw_panels(matched, 3, "Fitted / matched yield", Axis::Relative, "Reconstructed signal  |  " + jet_label(jet),
                "All selected opposite-sign fits / truth-matched primary + #Xi  #bullet  Fit-only errors where available",
                out / ("fit_vs_matched_" + jet));
  }
}

void plot_data(const Rows &rows, const Path &out)
{
  for (const auto &jet : jets)
  {
    const auto present = std::find_if(rows.begin(), rows.end(), [&](const Row &row) { return cell(row, "jet") == jet; });
    if (present == rows.end()) continue;
    std::vector<Panel> yields, staged_ratios, final_ratios;
    const auto add_series = [&](const Style &s, const std::string &prefix, bool ratio, Panel &panel, const Style &display) {
      Series series{display, {}};
      const std::string field = prefix + s.key;
      for (const auto &row : rows)
        if (cell(row, "jet") == jet && (!ratio || cell(row, field + "_status") == "ok"))
          add_value(series, row, field, field + "_fit_error", true);
      panel.series.push_back(std::move(series));
    };
    for (const auto &stage : stages)
    {
      Panel panel{stage.label, {}};
      for (const auto &s : species) add_series(s, stage.key, false, panel, s);
      add_series(lambda_sum, stage.key, false, panel, lambda_sum);
      yields.push_back(std::move(panel));
    }
    draw_panels(yields, 2, "Yield per bin", Axis::Count, "Data yield corrections  |  " + jet_label(jet),
                std::string("Charged decay channels  #bullet  ") + data_note, out / "corrected_yields" / ("stages_" + jet));

    Panel final_yield{"JC #minus PC / 2", {}};
    for (const auto &s : species) add_series(s, "", false, final_yield, s);
    add_series(lambda_sum, "", false, final_yield, lambda_sum);
    draw_panels({final_yield}, 1, "Corrected yield per bin", Axis::Count, "Final data yields  |  " + jet_label(jet),
                std::string("Branching fractions restored  #bullet  ") + data_note, out / "corrected_yields" / jet);

    for (const auto &ratio : ratios)
    {
      Panel progression{ratio.label, {}};
      for (const auto &stage : stages) add_series(ratio, stage.key, true, progression, stage);
      staged_ratios.push_back(std::move(progression));
      Panel final{ratio.label, {}};
      add_series(ratio, "", true, final, ratio);
      final_ratios.push_back(std::move(final));
    }
    draw_panels(staged_ratios, 2, "Ratio", Axis::Ratio, "Data ratio corrections  |  " + jet_label(jet),
                std::string("Charged decay channels  #bullet  ") + data_note, out / "ratio" / ("stages_" + jet));
    draw_panels(final_ratios, 2, "Corrected ratio", Axis::Ratio, "Final data ratios  |  " + jet_label(jet),
                std::string("JC #minus PC / 2, with branching fractions restored  #bullet  ") + data_note, out / "ratio" / jet);
  }
}

Rows optional_csv(const Path &path, const lfmc::Fields &required)
{
  if (!std::filesystem::exists(path))
  {
    std::cout << "No " << path.filename() << " available for preliminary plots\n";
    return {};
  }
  return lfmc::read_csv(path.string(), required);
}
}

void plot_preliminary(const char *input_dir, const char *output_dir, const char *combined = "nominal")
{
  using namespace lfjet_pre_plot;
  if (!input_dir || !*input_dir || !output_dir || !*output_dir || !combined || !*combined)
    throw std::invalid_argument("plot_preliminary requires input directory, output directory, and sample label");
  const Path in(input_dir), out(output_dir);
  const lfmc::Fields keys{"sample", "fold", "species", "region", "jet", "bin", "low", "high"};
  const auto index = index_rows(lfmc::read_csv((in / "bins.csv").string(), keys), combined, "all");
  if (index.empty()) throw std::runtime_error(std::string("No all-fold MC bins for ") + combined);
  lfmcplot::init();
  plot_efficiency(index, {"acceptance", {"A"}, {"T"}}, "Mother acceptance A / T", out / "geometric_acceptance");
  plot_efficiency(index, {"tracking", {"Pair"}, {"A"}}, "Tracking efficiency Pair / A", out / "tracking_efficiency");
  plot_efficiency(index, {"selection", {"F"}, {"Pair"}}, "Selection efficiency F / Pair", out / "selection_efficiency");
  plot_efficiency(index, {"efficiency", {"F"}, {"T"}}, "Total efficiency F / T", out / "total_efficiency");
  plot_feed_down(index, out / "feed_down");
  plot_response(read_response(in / "response.csv", combined), out / "response");
  plot_closures(index_rows(optional_csv(in / "closure.csv", keys), combined, "test"), out / "closure", false);
  plot_closures(index_rows(optional_csv(in / "fit_closure.csv", keys), combined, "test"), out / "closure", true);
  plot_data(optional_csv(in / "corrected_data.csv", {"jet", "bin", "pt_low", "pt_high"}), out);
}
