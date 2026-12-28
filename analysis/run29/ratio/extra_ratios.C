#include "../include/lfjet_csv.h"
#include "../include/ppg16_ratio.h"
#include "../include/v0_candidate_categories.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace lfjet_extra
{
using lfmc::Fields;
using lfmc::Row;
using Path = std::filesystem::path;
using Rows = std::vector<Row>;
constexpr double br_ks = .692, br_lambda = .641;
constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
const auto &edges = lambda_ks_jet::v0_pt_edges;
constexpr int npt = lambda_ks_jet::v0_pt_edges.size() - 1;
const std::array<std::string, 3> species{"Kshort", "Lambda", "LambdaBar"};
const std::array<std::string, 2> jets{"pt5_inf", "pt10_inf"};
const std::array<std::string, 4> stages{"raw", "primary", "feed_down", "corrected"};
const std::string lambda_ratio = "LambdaSumOver2Kshort";
const std::string charge_ratio = "LambdaOverLambdaBar";
using Key = std::tuple<std::string, std::string, int, std::string>; // region, jet, bin, species
using Bins = std::map<Key, Row>;
using Groups = std::map<std::pair<std::string, int>, Row>;

struct Yield
{
  double value = undefined, error = undefined;
  bool valid() const { return std::isfinite(value) && std::isfinite(error) && error >= 0.; }
};
using Yields = std::array<Yield, species.size()>;

std::string cell(double x) { return std::isfinite(x) ? lfmc::number(x) : ""; }

double number(const Row &row, const std::string &name)
{
  const auto &s = row.at(name);
  return s.empty() ? undefined : lfmc::as_double(s);
}

bool positive(double x) { return std::isfinite(x) && x > 0.; }

Yield scaled(const Yield &y, double factor)
{
  if (!y.valid() || !positive(factor)) return {};
  const Yield result{y.value * factor, y.error * factor};
  return result.valid() ? result : Yield{};
}

Yield lambda_sum(const Yields &y)
{
  if (!y[1].valid() || !y[2].valid()) return {};
  return {y[1].value + y[2].value, std::hypot(y[1].error, y[2].error)};
}

std::pair<Yield, std::string> ratio(const Yield &num, const Yield &den, double den_scale = 1.)
{
  if (!num.valid() || !den.valid()) return {{}, "invalid_input_yield"};
  if (den.value <= 0.) return {{}, "nonpositive_ratio_denominator"};
  const double bottom = den.value * den_scale;
  const double value = num.value / bottom;
  const Yield result{value, std::hypot(num.error / bottom, value * den.error / den.value)};
  if (!result.valid()) return {{}, "nonfinite_ratio"};
  return {result, "ok"};
}

void save_yield(Row &row, const std::string &name, const Yield &yield)
{
  row[name] = cell(yield.value);
  row[name + "_fit_error"] = cell(yield.error);
}

bool accepted_scope(const std::string &region, const std::string &jet)
{
  if (region == "Inclusive") return jet == "all";
  return (region == "PC+" || region == "PC-") &&
         std::find(jets.begin(), jets.end(), jet) != jets.end();
}

bool jet_threshold(const std::string &jet)
{
  return std::find(jets.begin(), jets.end(), jet) != jets.end();
}

int check_bin(const Row &row, const std::string &lo, const std::string &hi, const Path &source)
{
  const int bin = lfmc::as_int(row.at("bin"));
  if (bin < 0 || bin >= npt ||
      !(std::abs(number(row, lo) - edges[bin]) <= 1.e-8 &&
        std::abs(number(row, hi) - edges[bin + 1]) <= 1.e-8))
    throw std::invalid_argument("Missing or incompatible V0 pT bin edges in " + source.string());
  return bin;
}

Bins read_extra_bins(const Path &path, bool fits)
{
  Fields required{"region", "jet", "bin", "species"};
  const Fields fields = fits ? Fields{"pt_low", "pt_high", "fit_ok", "fit_state", "N_signal", "N_signal_error"}
                             : Fields{"sample", "fold", "low", "high", "T", "R", "XiCharged", "XiNeutral",
                                      "Other", "Unknown", "correction", "neff_T", "neff_R"};
  required.insert(required.end(), fields.begin(), fields.end());
  Bins bins;
  for (auto &row : lfmc::read_csv(path.string(), required))
  {
    if (!fits && (row.at("sample") != "nominal" || row.at("fold") != "all")) continue;
    const auto &region = row.at("region");
    const auto &jet = row.at("jet");
    const auto &name = row.at("species");
    if (!accepted_scope(region, jet)) continue;
    // Correct measured yields only to the same mother eta range.
    if(!fits && row.count("neff_A") && region=="Inclusive"){
      row["T"]=row.at("A");row["neff_T"]=row.at("neff_A");
    }
    if (std::find(species.begin(), species.end(), name) == species.end())
      throw std::invalid_argument("Unsupported V0 species in " + path.string());
    const auto bin = check_bin(row, fits ? "pt_low" : "low", fits ? "pt_high" : "high", path);
    const Key key{region, jet, bin, name};
    if (!bins.emplace(key, std::move(row)).second)
      throw std::invalid_argument("Duplicate regional bin in " + path.string());
  }
  if (bins.empty()) throw std::invalid_argument("No inclusive or single-cone inputs in " + path.string());
  return bins;
}

Groups read_main(const Path &path)
{
  Fields required{"jet", "bin", "pt_low", "pt_high", "sample", "fold", "output_scope", "br_ks", "br_lambda"};
  for (const auto &name : species)
    for (const auto &suffix : {"", "_fit_error", "_PC_corrected", "_PC_corrected_fit_error"})
      required.push_back(name + suffix);
  Groups bins;
  for (auto &row : lfmc::read_csv(path.string(), required))
  {
    const auto jet = row.at("jet");
    if (!jet_threshold(jet)) continue;
    if (row.at("sample") != "nominal" || row.at("fold") != "all" ||
        row.at("output_scope") != "conditional_recorded_truth_decay" ||
        !(std::abs(number(row, "br_ks") - br_ks) < 1.e-12 &&
          std::abs(number(row, "br_lambda") - br_lambda) < 1.e-12))
      throw std::invalid_argument("Use preliminary corrected_data.csv with BR(Kshort)=0.692 and BR(Lambda)=0.641");
    const auto bin = check_bin(row, "pt_low", "pt_high", path);
    if (!bins.emplace(std::make_pair(jet, bin), std::move(row)).second)
      throw std::invalid_argument("Duplicate data correction bin in " + path.string());
  }
  for (const auto &jet : jets)
    if (!bins.count({jet, 0}))
      throw std::invalid_argument("Main data correction is missing " + jet + " bins");
  return bins;
}

std::array<Yield, stages.size()> extra_yields(Row &out, const std::string &name,
                                             const Row *fit, const Row *factor, double br)
{
  const auto prefix = name + "_";
  std::array<Yield, stages.size()> result;
  out[prefix + "fit_status"] = fit ? "invalid_fit" : "missing_fit";
  out[prefix + "primary_status"] = factor ? "no_primary_mc_support" : "missing_factor";
  out[prefix + "feed_down_status"] = factor ? "no_primary_mc_support" : "missing_factor";
  if (fit)
  {
    const auto &ok = fit->at("fit_ok");
    out[prefix + "fit_state"] = fit->at("fit_state");
    const Yield yield{number(*fit, "N_signal"), number(*fit, "N_signal_error")};
    if ((ok == "True" || ok == "true" || ok == "1") && fit->at("fit_state") == "ok" &&
        yield.valid() && yield.value >= 0.)
    {
      result[0] = yield;
      out[prefix + "fit_status"] = "ok";
    }
  }
  if (!factor) return result;
  for (const auto *field : {"T", "R", "XiCharged", "XiNeutral", "Other", "Unknown",
                           "correction", "neff_T", "neff_R"})
    out[prefix + field] = cell(number(*factor, field));

  const double t = number(*factor, "T"), r = number(*factor, "R");
  if (!positive(t) || !positive(r) || !positive(t / r)) return result;
  out[prefix + "primary_status"] = "ok";
  result[1] = scaled(result[0], t / r);

  const double x_charged = number(*factor, "XiCharged"), x_neutral = number(*factor, "XiNeutral");
  const double other = number(*factor, "Other"), unknown = number(*factor, "Unknown");
  const double c = t / (r + x_charged + x_neutral), recorded = number(*factor, "correction");
  if (!(x_charged >= 0. && x_neutral >= 0. && other >= 0. && unknown >= 0.) || !positive(c) ||
      !positive(recorded) || std::abs(recorded - c) > 3.e-5 * std::max(recorded, c))
  {
    out[prefix + "feed_down_status"] = "invalid_feed_down_factor";
    return result;
  }
  out[prefix + "feed_down_status"] = other > 0. || unknown > 0. ? "unresolved_mc_origins" : "ok";
  result[2] = scaled(result[0], c);
  result[3] = scaled(result[2], 1. / br);
  return result;
}

Fields extra_fields()
{
  Fields result{"region", "jet", "bin", "pt_low", "pt_high", "sample", "fold", "output_scope",
                "br_ks", "br_lambda", "uncertainty"};
  for (const auto &name : species)
    for (const auto *field : {"fit_status", "fit_state", "primary_status", "feed_down_status", "T", "R",
                             "XiCharged", "XiNeutral", "Other", "Unknown", "correction", "neff_T", "neff_R"})
      result.push_back(name + "_" + field);
  for (const auto &stage : stages)
  {
    for (const auto &name : species)
      result.insert(result.end(), {stage + "_" + name, stage + "_" + name + "_fit_error"});
    for (const auto &name : {lambda_ratio, charge_ratio})
      result.insert(result.end(), {stage + "_" + name, stage + "_" + name + "_fit_error", stage + "_" + name + "_status"});
  }
  return result;
}

Rows build_extra(const Bins &fits, const Bins &factors)
{
  std::vector<std::pair<std::string, std::string>> scopes{{"Inclusive", "all"}};
  for (const auto &jet : jets)
    for (const auto *region : {"PC+", "PC-"})
      scopes.emplace_back(region, jet);

  Rows rows;
  auto lookup = [](const Bins &table, const Key &key) -> const Row * {
    const auto it = table.find(key);
    return it == table.end() ? nullptr : &it->second;
  };
  for (const auto &[region, jet] : scopes)
    for (int bin = 0; bin < npt; ++bin)
    {
      Row row{{"region", region}, {"jet", jet}, {"bin", std::to_string(bin)},
              {"pt_low", cell(edges[bin])}, {"pt_high", cell(edges[bin + 1])},
              {"sample", "nominal"}, {"fold", "all"}, {"output_scope", "conditional_recorded_truth_decay"},
              {"br_ks", cell(br_ks)}, {"br_lambda", cell(br_lambda)}, {"uncertainty", "fit_only_uncorrelated"}};
      std::array<Yields, stages.size()> estimates;
      for (std::size_t i = 0; i < species.size(); ++i)
      {
        const auto &name = species[i];
        const Key key{region, jet, bin, name};
        const auto values = extra_yields(row, name, lookup(fits, key), lookup(factors, key), i == 0 ? br_ks : br_lambda);
        for (std::size_t stage = 0; stage < stages.size(); ++stage)
        {
          estimates[stage][i] = values[stage];
          save_yield(row, stages[stage] + "_" + name, values[stage]);
        }
      }
      for (std::size_t i = 0; i < stages.size(); ++i)
      {
        const auto &y = estimates[i];
        const auto [sum, sum_status] = ratio(lambda_sum(y), y[0], 2.);
        const auto [charge, charge_status] = ratio(y[1], y[2]);
        const auto sum_key = stages[i] + "_" + lambda_ratio;
        const auto charge_key = stages[i] + "_" + charge_ratio;
        save_yield(row, sum_key, sum);
        save_yield(row, charge_key, charge);
        row[sum_key + "_status"] = sum_status;
        row[charge_key + "_status"] = charge_status;
      }
      rows.push_back(std::move(row));
    }
  return rows;
}

struct Point
{
  double low, x, high, y, error_low, error_high;
};
struct Series
{
  std::string name, label;
  int color, marker;
  std::vector<Point> points{};
};
struct Panel
{
  std::string title, axis;
  std::vector<Series> series;
};

Yield read_yield(const Row &row, const std::string &name)
{
  return {number(row, name), number(row, name + "_fit_error")};
}

void add(Series &series, double low, double high, const Yield &y)
{
  if (y.valid())
    series.points.push_back({low, (low + high) / 2., high, y.value, y.error, y.error});
}

std::vector<Series> species_series()
{
  return {{"Kshort", "K_{S}^{0}", kAzure + 2, 20},
          {"Lambda", "#Lambda", kRed + 1, 21}, {"LambdaBar", "#bar{#Lambda}", kMagenta + 2, 22}};
}

const char *threshold(const std::string &jet)
{
  return jet == "pt5_inf" ? "Jet p_{T} > 5 GeV/c" : "Jet p_{T} > 10 GeV/c";
}

void draw_panel(TCanvas &canvas, int pad, const Panel &panel,
                std::vector<std::unique_ptr<TGraphAsymmErrors>> &graphs)
{
  canvas.cd(pad);
  gPad->SetTicks(1, 1);
  gPad->SetMargin(.14, .05, .12, .18);
  double bottom = 0., top = 0.;
  for (const auto &s : panel.series)
    for (const auto &point : s.points)
    {
      bottom = std::min(bottom, point.y - point.error_low);
      top = std::max(top, point.y + point.error_high);
    }
  const double height = top > bottom ? top - bottom : 1.;
  auto *frame = gPad->DrawFrame(edges.front(), bottom < 0. ? bottom - .08 * height : 0.,
                                edges.back(), top + .52 * height);
  frame->SetTitle((";V^{0} p_{T} [GeV/c];" + panel.axis).c_str());
  frame->GetYaxis()->SetTitleOffset(1.46);
  auto *legend = new TLegend(.17, .61, .92, .81);
  legend->SetBit(TObject::kCanDelete);
  legend->SetFillStyle(0);
  legend->SetBorderSize(0);
  legend->SetTextSize(.035);
  for (const auto &s : panel.series)
  {
    if (s.points.empty()) continue;
    auto graph = std::make_unique<TGraphAsymmErrors>();
    graph->SetName((std::to_string(pad) + "_" + s.name).c_str());
    graph->SetTitle(s.label.c_str());
    graph->SetMarkerStyle(s.marker);
    graph->SetMarkerSize(1.1);
    graph->SetMarkerColor(s.color);
    graph->SetLineColor(s.color);
    graph->SetLineWidth(2);
    for (std::size_t i = 0; i < s.points.size(); ++i)
    {
      const auto &p = s.points[i];
      graph->SetPoint(i, p.x, p.y);
      graph->SetPointError(i, p.x - p.low, p.high - p.x, p.error_low, p.error_high);
    }
    graph->Draw("P SAME");
    legend->AddEntry(graph.get(), s.label.c_str(), "pe");
    graphs.push_back(std::move(graph));
  }
  legend->Draw();
  TLatex text;
  text.SetNDC();
  text.SetTextSize(.039);
  text.DrawLatex(.14, .943, panel.title.c_str());
  text.SetTextSize(.029);
  text.DrawLatex(.14, .903, "sPHENIX analysis nominal");
  if (std::all_of(panel.series.begin(), panel.series.end(), [](const Series &s) { return s.points.empty(); }))
    text.DrawLatex(.26, .52, "No supported bins");
}

void save_plot(const Path &base, const Panel &left, const Panel &right, bool digitized = false)
{
  std::vector<std::unique_ptr<TGraphAsymmErrors>> graphs;
  TCanvas canvas(base.filename().c_str(), "", 1260, 600);
  canvas.Divide(2, 1, .006, .004);
  draw_panel(canvas, 1, left, graphs);
  draw_panel(canvas, 2, right, graphs);
  if (digitized)
  {
    canvas.cd(2);
    TLatex note;
    note.SetNDC();
    note.SetTextColor(kBlue + 1);
    note.SetTextSize(.025);
    note.DrawLatex(.14, .868, "PPG-16 points and visible error extents are approximate.");
    note.DrawLatex(.14, .839, "Blinded scale. Not comparable to absolute ratios.");
  }
  const auto stem = base.string();
  canvas.SaveAs((stem + ".png").c_str());
  canvas.SaveAs((stem + ".pdf").c_str());
  for (const auto *suffix : {".png", ".pdf"})
    if (std::filesystem::file_size(stem + suffix) == 0)
      throw std::runtime_error("Empty plot file: " + stem + suffix);
  TFile root((stem + ".root").c_str(), "RECREATE");
  if (root.IsZombie() || !root.IsWritable()) throw std::runtime_error("Cannot write " + stem + ".root");
  TNamed("output_scope", "conditional_recorded_truth_decay").Write();
  TNamed("uncertainty", "Fit errors only, propagated as independent").Write();
  if (digitized)
    TNamed("ppg16", "06/05/2026 approximate digitization; blinded internal ratio, no absolute comparison").Write();
  for (auto &graph : graphs)
    if (graph->Write() <= 0) throw std::runtime_error("Cannot write plot graph in " + stem + ".root");
  if (canvas.Write("canvas") <= 0 || root.TestBit(TFile::kWriteError))
    throw std::runtime_error("Cannot write plot canvas in " + stem + ".root");
  root.Close();
  if (root.TestBit(TFile::kWriteError))
    throw std::runtime_error("Cannot close " + stem + ".root after writing");
}

void save_extra_plots(const Path &dir, const Rows &rows)
{
  const std::array<const char *, stages.size()> labels{
      "Raw", "Primary efficiency", "Efficiency + #Xi feed-down", "Efficiency + #Xi feed-down + BR"};
  const std::array<int, stages.size()> colors{kGray + 2, kAzure + 2, kOrange + 7, kRed + 1};
  for (const auto &jet : {"all", "pt5_inf", "pt10_inf"})
    for (const auto &region : {"Inclusive", "PC+", "PC-"})
    {
      if (!accepted_scope(region, jet)) continue;
      const std::string title = std::string(region) == "Inclusive"
          ? "Inclusive V^{0} (BC=0, |#eta_{V^{0}}| < 1.1)"
          : std::string(region) + " | " + threshold(jet);
      Panel left{title, "Corrected yields", species_series()};
      Panel right{title, "(#Lambda + #bar{#Lambda}) / (2K_{S}^{0})", {}};
      for (std::size_t i = 0; i < stages.size(); ++i)
        right.series.push_back({stages[i], labels[i], colors[i], static_cast<int>(20 + i)});
      for (const auto &row : rows)
      {
        if (row.at("region") != region || row.at("jet") != jet) continue;
        const double lo = number(row, "pt_low"), hi = number(row, "pt_high");
        for (auto &s : left.series) add(s, lo, hi, read_yield(row, "corrected_" + s.name));
        for (auto &s : right.series) add(s, lo, hi, read_yield(row, s.name + "_" + lambda_ratio));
      }
      const auto filename = std::string(region) == "Inclusive" ? "v0_extra_inclusive"
          : std::string("v0_extra_") + (std::string(region) == "PC+" ? "pcplus_" : "pcminus_") + jet;
      save_plot(dir / filename, left, right);
    }
}

void save_final_plots(const Path &dir, const Groups &main, const Rows &extra, bool show_ppg16)
{
  Rows points;
  for (const auto &jet : jets)
  {
    Panel left{std::string(threshold(jet)) + " | UE-subtracted", "Corrected yields", species_series()};
    Panel right{threshold(jet), "(#Lambda + #bar{#Lambda}) / (2K_{S}^{0})",
                {{"in_jets", "In jets w/ corr.", kRed + 1, 20},
                 {"pc_pooled", "Perpendicular cone w/ corr.", kGreen + 2, 25},
                 {"inclusive_bc0", "Inclusive BC=0 w/ corr.", kBlack, 33}}};

    auto save = [&](Series &s, double lo, double hi, const Yield &y, const std::string &status) {
      add(s, lo, hi, y);
      points.push_back({{"jet", jet}, {"series", s.name}, {"pt_low", cell(lo)},
                        {"pt", cell((lo + hi) / 2.)}, {"pt_high", cell(hi)}, {"value", cell(y.value)},
                        {"error_low", cell(y.error)}, {"error_high", cell(y.error)}, {"status", status},
                        {"source", "Run 29 analysis nominal"}, {"uncertainty", "fit_only_uncorrelated"}});
    };
    for (int bin = 0; bin < npt; ++bin)
    {
      const double lo = edges[bin], hi = edges[bin + 1];
      const auto found = main.find({jet, bin});
      Yields in_jets, pc;
      if (found != main.end())
        for (std::size_t s = 0; s < species.size(); ++s)
        {
          in_jets[s] = read_yield(found->second, species[s]);
          pc[s] = read_yield(found->second, species[s] + "_PC_corrected");
          add(left.series[s], lo, hi, in_jets[s]);
        }
      const std::array<Yields, 2> regions{in_jets, pc};
      for (std::size_t i = 0; i < regions.size(); ++i)
      {
        const auto [value, status] = ratio(lambda_sum(regions[i]), regions[i][0], 2.);
        save(right.series[i], lo, hi, value, status);
      }
      const auto inclusive = std::find_if(extra.begin(), extra.end(), [bin](const Row &row) {
        return row.at("region") == "Inclusive" && lfmc::as_int(row.at("bin")) == bin;
      });
      const auto key = "corrected_" + lambda_ratio;
      save(right.series[2], lo, hi, read_yield(*inclusive, key), inclusive->at(key + "_status"));
    }
    if (show_ppg16)
    {
      right.series.push_back({"ppg16_digitized", "PPG-16 blinded (6/5/26)", kBlue + 1, 24});
      auto &ppg = right.series.back();
      for (const auto &p : lambda_ks_jet::ppg16::points)
      {
        ppg.points.push_back({p.pt_low, p.pt, p.pt_high, p.ratio, p.error_low, p.error_high});
        points.push_back({{"jet", jet}, {"series", ppg.name}, {"pt_low", cell(p.pt_low)}, {"pt", cell(p.pt)},
                          {"pt_high", cell(p.pt_high)}, {"value", cell(p.ratio)}, {"error_low", cell(p.error_low)},
                          {"error_high", cell(p.error_high)}, {"status", "approximate_digitization"},
                          {"source", "PPG-16 6/5/26 prototype; blinded corrected scale"},
                          {"uncertainty", "visible_error_extents_meaning_unverified"}});
      }
    }
    save_plot(dir / ("v0_final_" + jet), left, right, show_ppg16);
  }
  lfmc::write_csv((dir / "final_ratio_points.csv").string(),
                   {"jet", "series", "pt_low", "pt", "pt_high", "value", "error_low", "error_high",
                    "status", "source", "uncertainty"}, points);
}
}

void extra_ratios(const char *input_dir, const char *output_dir, bool show_ppg16 = false)
{
  using namespace lfjet_extra;
  if (!input_dir || !*input_dir || !output_dir || !*output_dir)
    throw std::invalid_argument("Provide input and output directories to extra_ratios");
  const Path input(input_dir), output(output_dir);
  const auto fit = read_extra_bins(input / "extra_data_fits.csv", true);
  const auto factors = read_extra_bins(input / "bins.csv", false);
  const auto main = read_main(input / "corrected_data.csv");
  const auto extra = build_extra(fit, factors);
  std::filesystem::create_directories(output);
  gROOT->SetBatch(true);
  lfmc::write_csv((output / "extra_corrected_data.csv").string(), extra_fields(), extra);
  save_extra_plots(output, extra);
  save_final_plots(output, main, extra, show_ppg16);
}
