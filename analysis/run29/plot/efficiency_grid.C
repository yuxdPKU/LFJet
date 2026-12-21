// Run 29 Lambda and Kshort efficiency overview for the three unpooled cones.
#include "../include/lfjet_csv.h"
#include "../include/v0_candidate_categories.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TLine.h>
#include <TPad.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace lfjet_grid
{
namespace fs = std::filesystem;
using lfmc::Row;
const auto &edges = lambda_ks_jet::v0_pt_edges;
constexpr std::size_t bins = lambda_ks_jet::v0_pt_edges.size() - 1;
constexpr std::size_t metrics = 4;
constexpr double nan = std::numeric_limits<double>::quiet_NaN();

struct Metric
{
  const char *column;
  const char *field;
  const char *numerator;
  const char *denominator;
  const char *label;
  const char *color;
  int marker;
};

const std::array<Metric, metrics> definitions{{
    {"acceptance", "acceptance", "A", "T", "Acceptance A/T", "#2169A6", 24},
    {"tracking", "tracking", "M", "A", "Tracking M/A", "#267A51", 25},
    {"selection", "selection", "K", "M", "Selection K/M", "#AC4526", 26},
    {"product", "inside_efficiency", "K", "T", "Product K/T", "#18213A", 20}}};
const std::array<std::string, 3> species{{"Lambda", "Kshort", "Ratio"}};
const std::array<std::string, 3> region{{"JC", "PC+", "PC-"}};
const std::array<std::string, 3> filename_region{{"JC", "PCplus", "PCminus"}};
const std::array<const char *, 3> row_labels{{"#Lambda", "K_{S}^{0}", "#epsilon_{#Lambda} / #epsilon_{K_{S}^{0}}"}};

struct Estimate
{
  double value = nan;
  double low = nan;
  double high = nan;
  bool valid() const { return std::isfinite(value); }
};

using Estimates = std::array<Estimate, metrics>;
using Panel = std::array<Estimates, bins>;
using Grid = std::array<std::array<Panel, 3>, 3>;

Estimate read_efficiency(const Row &row, const Metric &definition)
{
  const double num = lfmc::as_double(row.at(definition.numerator));
  const double den = lfmc::as_double(row.at(definition.denominator));
  const double sumw2 = lfmc::as_double(row.at(std::string("sumw2_") + definition.denominator));
  if (!std::isfinite(num) || !std::isfinite(den) || !std::isfinite(sumw2) ||
      num < 0. || den < 0. || sumw2 < 0. || num > den + 1e-9 * std::max(1., den))
    throw std::runtime_error("Invalid nested MC counts for " + std::string(definition.column));
  if (den == 0.) return {};

  const auto &cell = row.at(definition.field);
  if (cell.empty()) return {};
  const double input = lfmc::as_double(cell);
  if (!std::isfinite(input) || std::abs(input - num / den) > 1e-8)
    throw std::runtime_error("Efficiency disagrees with counts in " + std::string(definition.field));
  const double estimate = std::clamp(input, 0., 1.);
  if (sumw2 == 0.) return {estimate, nan, nan};

  // A weighted-binomial approximation with n_eff = (sum w)^2 / sum w^2, z = 1.
  const double n = den * (den / sumw2);
  if (!std::isfinite(n) || n <= 0.) return {estimate, nan, nan};
  const double center = (n * estimate + .5) / (n + 1.);
  const double width = std::sqrt(n * estimate * (1. - estimate) + .25) / (n + 1.);
  return {estimate, std::min(estimate, std::max(0., center - width)),
          std::max(estimate, std::min(1., center + width))};
}

Grid read_grid(const fs::path &table, const std::string &sample, const std::string &jet)
{
  lfmc::Fields required{"sample", "fold", "species", "region", "jet", "bin", "low", "high"};
  for (const auto &m : definitions)
  {
    for (const auto *field : {m.field, m.numerator, m.denominator})
      if (std::find(required.begin(), required.end(), field) == required.end()) required.push_back(field);
    required.push_back(std::string("sumw2_") + m.denominator);
  }

  Grid grid{};
  std::array<std::array<std::array<bool, bins>, 3>, 2> seen{};
  unsigned selected_rows = 0;
  for (const auto &row : lfmc::read_csv(table.string(), required))
  {
    if (row.at("sample") != sample || row.at("fold") != "all" || row.at("jet") != jet) continue;
    const auto sp = std::find(species.begin(), species.begin() + 2, row.at("species"));
    const auto cone = std::find(region.begin(), region.end(), row.at("region"));
    if (sp == species.begin() + 2 || cone == region.end()) continue;
    const auto s = sp - species.begin();
    const auto c = cone - region.begin();
    const int b = lfmc::as_int(row.at("bin"));
    if (b < 0 || static_cast<std::size_t>(b) >= bins || seen[s][c][b])
      throw std::runtime_error("Invalid or duplicate bin in " + table.string());
    seen[s][c][b] = true;
    ++selected_rows;
    const double low = lfmc::as_double(row.at("low")), high = lfmc::as_double(row.at("high"));
    if (!(std::abs(low - edges[b]) < 1e-8 && std::abs(high - edges[b + 1]) < 1e-8))
      throw std::runtime_error("Unexpected V0 pT edges in " + table.string());
    for (std::size_t m = 0; m < metrics; ++m)
      grid[s][c][b][m] = read_efficiency(row, definitions[m]);
  }
  if (selected_rows == 0)
    throw std::runtime_error("No all-fold Lambda or Kshort rows for " + sample + "/" + jet);
  for (std::size_t c = 0; c < region.size(); ++c)
    for (std::size_t b = 0; b < bins; ++b)
      for (std::size_t m = 0; m < metrics; ++m)
      {
        const auto &num = grid[0][c][b][m];
        const auto &den = grid[1][c][b][m];
        if (num.valid() && den.valid() && den.value > 0.)
        {
          const double ratio = num.value / den.value;
          if (std::isfinite(ratio)) grid[2][c][b][m].value = ratio;
        }
      }
  return grid;
}

std::string finite(double x)
{
  return std::isfinite(x) ? lfmc::number(x) : "";
}

void write_csv(const fs::path &out, const Grid &grid, const std::string &sample, const std::string &jet)
{
  lfmc::Fields fields{"sample", "fold", "jet", "species", "region", "bin", "low", "high", "y_interval"};
  for (const auto &metric : definitions)
  {
    const std::string field = metric.column;
    for (const auto &name : {field, field + "_interval_low", field + "_interval_high"}) fields.push_back(name);
  }
  std::vector<Row> rows;
  for (std::size_t s = 0; s < species.size(); ++s)
    for (std::size_t c = 0; c < region.size(); ++c)
      for (std::size_t b = 0; b < bins; ++b)
      {
        Row row{{"sample", sample}, {"fold", "all"}, {"jet", jet}, {"species", species[s]},
                {"region", region[c]}, {"bin", std::to_string(b)}, {"low", finite(edges[b])}, {"high", finite(edges[b + 1])},
                {"y_interval", s == 2 ? "central_only" : "wilson_eff_n_68"}};
        for (std::size_t m = 0; m < metrics; ++m)
        {
          const auto &p = grid[s][c][b][m];
          const std::string name = definitions[m].column;
          row.emplace(name, finite(p.value));
          row.emplace(name + "_interval_low", finite(p.low));
          row.emplace(name + "_interval_high", finite(p.high));
        }
        rows.push_back(std::move(row));
      }
  lfmc::write_csv(out.string(), fields, rows);
}

void title(double x, double y, const std::string &text, double size, int color = kBlack, int font = 42, int align = 11)
{
  TLatex label;
  label.SetNDC();
  label.SetTextAlign(align);
  label.SetTextColor(color);
  label.SetTextFont(font);
  label.SetTextSize(size);
  label.DrawLatex(x, y, text.c_str());
}

void style(TGraphAsymmErrors &graph, std::size_t metric, bool ratio = false)
{
  const auto &m = definitions[metric];
  const int color = TColor::GetColor(m.color);
  const bool product = metric + 1 == metrics;
  graph.SetLineColor(color);
  graph.SetMarkerColor(color);
  graph.SetMarkerStyle(m.marker);
  graph.SetMarkerSize(product ? 1.22 : 1.0);
  graph.SetLineWidth(product ? (ratio ? 4 : 3) : 1);
}

void points(const Panel &panel, std::size_t metric, bool ratio)
{
  // Use separate graphs for contiguous runs of bins so lines stop at missing support.
  TGraphAsymmErrors *graph = nullptr;
  for (std::size_t b = 0; b < bins; ++b)
  {
    const auto &p = panel[b][metric];
    if (!p.valid())
    {
      graph = nullptr;
      continue;
    }
    if (!graph)
    {
      graph = new TGraphAsymmErrors();
      graph->SetName((std::string(definitions[metric].column) + "_from_bin" + std::to_string(b)).c_str());
      graph->SetBit(TObject::kCanDelete);
      style(*graph, metric, ratio);
      graph->Draw("LPZ SAME");
    }
    const auto i = graph->GetN();
    const double x = (edges[b] + edges[b + 1]) / 2.;
    graph->SetPoint(i, x, p.value);
    graph->SetPointError(i, 0., 0., std::isfinite(p.low) ? p.value - p.low : 0.,
                         std::isfinite(p.high) ? p.high - p.value : 0.);
  }
}

double ratio_max(const Grid &grid)
{
  double maximum = 1.2;
  for (const auto &panel : grid[2])
    for (const auto &estimates : panel)
      for (const auto &p : estimates)
        if (p.valid()) maximum = std::max(maximum, p.value);
  return maximum * 1.13;
}

void draw_panel(TVirtualPad &pad, const Panel &panel, bool ratio, double top,
                bool show_x_title, bool show_y_labels, bool standalone = false)
{
  pad.cd();
  pad.SetLeftMargin(standalone ? .095 : (show_y_labels ? .142 : .052));
  pad.SetRightMargin(.049);
  pad.SetTopMargin(.065);
  pad.SetBottomMargin(show_x_title ? .23 : .15);
  pad.SetTicks(1, 1);
  auto *frame = pad.DrawFrame(edges.front(), 0., edges.back(), top);
  frame->SetStats(false);
  auto *x = frame->GetXaxis(), *y = frame->GetYaxis();
  x->SetNdivisions(505);
  y->SetNdivisions(ratio ? 505 : 503);
  if (show_x_title) x->SetTitle("V^{0} p_{T} (GeV/c)");
  x->SetTitleOffset(.92);
  x->SetTitleSize(standalone ? .07 : .086);
  for (auto *axis : {x, y})
  {
    axis->SetTitleFont(42);
    axis->SetLabelFont(42);
    axis->SetLabelSize(standalone ? .06 : .077);
    axis->SetTickLength(.024);
  }
  if (!show_y_labels) y->SetLabelSize(0.);
  if (ratio)
  {
    auto *guide = new TLine(edges.front(), 1., edges.back(), 1.);
    guide->SetLineColor(kGray + 2);
    guide->SetLineStyle(2);
    guide->SetLineWidth(2);
    guide->SetBit(TObject::kCanDelete);
    guide->Draw();
  }
  bool populated = false;
  for (const auto &estimates : panel)
    for (const auto &estimate : estimates) populated = populated || estimate.valid();
  if (!populated) title(.56, .48, "No supported bins", .09, kGray + 2, 42, 22);
  for (std::size_t m = 0; m < metrics; ++m) points(panel, m, ratio);
  pad.Modified();
}

std::string jet_label(const std::string &jet)
{
  if (jet == "pt5_inf") return "jet p_{T} > 5 GeV/c";
  if (jet == "pt5_10") return "5 < jet p_{T} #leq 10 GeV/c";
  if (jet == "pt10_inf") return "jet p_{T} > 10 GeV/c";
  throw std::invalid_argument("Unknown jet interval " + jet);
}

void legend(TCanvas &canvas)
{
  canvas.cd();
  auto *key = new TLegend(.20, .926, .95, .974);
  key->SetBit(TObject::kCanDelete);
  key->SetBorderSize(0);
  key->SetFillStyle(0);
  key->SetNColumns(4);
  key->SetTextFont(42);
  key->SetTextSize(.025);
  for (std::size_t m = 0; m < metrics; ++m)
  {
    TGraphAsymmErrors example;
    style(example, m);
    auto *entry = key->AddEntry(static_cast<TObject *>(nullptr), definitions[m].label, "lp");
    example.TAttLine::Copy(*entry);
    example.TAttMarker::Copy(*entry);
    if (m + 1 == metrics) entry->SetTextFont(62);
  }
  key->Draw();
}

void plot(TCanvas &canvas, const Grid &grid, const std::string &jet, double ratio_top)
{
  canvas.cd();
  title(.036, .943, "sPHENIX Internal", .022, kGray + 3, 62);
  legend(canvas);
  title(.036, .023, "Run 29 MDC2 p+p   #upoint   anti-k_{T}, R = 0.4   #upoint   " + jet_label(jet), .017, kGray + 2);
  title(.965, .023, "Upper rows 68% weighted intervals   #upoint   Ratios central only", .017, kGray + 2, 42, 31);
  for (std::size_t c = 0; c < region.size(); ++c)
    title(.218 + .296 * c, .897, region[c], .026, kBlack, 62, 22);
  for (std::size_t r = 0; r < species.size(); ++r)
  {
    canvas.cd();
    title(.038, .769 - .265 * r, row_labels[r], .023, kBlack, 62, 22);
    for (std::size_t c = 0; c < region.size(); ++c)
    {
      canvas.cd();
      const double x = .073 + .296 * c, y = .616 - .265 * r;
      const auto name = species[r] + "_" + filename_region[c];
      auto *pad = new TPad(name.c_str(), "", x, y, x + .29, y + .266);
      pad->SetBit(TObject::kCanDelete);
      pad->Draw();
      draw_panel(*pad, grid[r][c], r == 2, r == 2 ? ratio_top : 1.04, r == 2, c == 0);
    }
  }
}

void save_picture(TCanvas &canvas, const fs::path &name)
{
  canvas.Modified();
  canvas.Update();
  canvas.SaveAs(name.c_str());
  if (!fs::is_regular_file(name) || fs::file_size(name) == 0)
    throw std::runtime_error("Failed to write " + name.string());
}
}

void efficiency_grid(const char *tables, const char *out, const char *sample = "nominal", const char *jet = "pt5_inf")
{
  using namespace lfjet_grid;
  if (!tables || !*tables || !out || !*out || !sample || !*sample || !jet || !*jet)
    throw std::invalid_argument("Provide tables, output, sample, and jet interval");
  const fs::path input(tables), output(out);
  const auto table = fs::is_directory(input) ? input / "bins.csv" : input;
  if (fs::weakly_canonical(table) == fs::weakly_canonical(output / "efficiency_grid.csv"))
    throw std::invalid_argument("The grid CSV must differ from the input table");
  const auto grid = read_grid(table, sample, jet);
  const double maximum = ratio_max(grid);
  fs::create_directories(output);
  TCanvas overview("efficiency_grid", "", 1680, 945);
  overview.SetCanvasSize(1680, 945);
  plot(overview, grid, jet, maximum);
  save_picture(overview, output / "efficiency_grid.png");
  save_picture(overview, output / "efficiency_grid.pdf");
  {
    TFile root_file((output / "efficiency_grid.root").c_str(), "RECREATE");
    if (root_file.IsZombie() || overview.Write() <= 0)
      throw std::runtime_error("Failed to save efficiency_grid.root");
    root_file.Close();
  }
  write_csv(output / "efficiency_grid.csv", grid, sample, jet);
  for (std::size_t s = 0; s < species.size(); ++s)
    for (std::size_t c = 0; c < region.size(); ++c)
    {
      const auto name = species[s] + "_" + filename_region[c];
      TCanvas panel((name + "_single").c_str(), "", 870, 460);
      draw_panel(panel, grid[s][c], s == 2, s == 2 ? maximum : 1.04, s == 2, true, true);
      save_picture(panel, output / (name + ".png"));
    }
}
