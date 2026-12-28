#include "../../style/MC29Style.h"
// Run 29 preliminary control, fitted closure, and migration figures.
#include "../include/lfjet_csv.h"
#include "../include/v0_candidate_categories.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
using namespace lfmc;
using Path = std::filesystem::path;
constexpr auto &v0_edges = lambda_ks_jet::v0_pt_edges;
constexpr int n_v0 = v0_edges.size() - 1;
constexpr std::array<int, 10> jet_edges{0, 5, 10, 15, 20, 25, 30, 40, 60, 100};
constexpr double unavailable = std::numeric_limits<double>::quiet_NaN();
const Fields cones{"JC", "PC+", "PC-", "outcone"};

struct Species
{
  std::string name, label;
  int color, marker;
};
const std::array<Species, 3> species{{
    {"Kshort", "K_{S}^{0}", kAzure + 2, 20},
    {"Lambda", "#Lambda", kRed + 1, 21},
    {"LambdaBar", "#bar{#Lambda}", kViolet + 2, 22},
}};
struct Threshold
{
  int pt;
  std::string group;
};
const std::array<Threshold, 2> thresholds{{{5, "pt5_inf"}, {10, "pt10_inf"}}};

double read_number(const Row &row, const std::string &field)
{
  const auto it = row.find(field);
  return it == row.end() || it->second.empty() ? unavailable : as_double(it->second);
}

bool positive(double n) { return std::isfinite(n) && n > 0.; }

std::string interval(double low, double high)
{
  std::ostringstream result;
  result << low << "-" << high;
  return result.str();
}

std::string threshold_label(const Threshold &cut)
{
  return "Jet p_{T} > " + std::to_string(cut.pt) + " GeV";
}

void label(double x, double y, const std::string &text, double size)
{
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(size);
  latex.SetTextFont(42);
  latex.DrawLatex(x, y, text.c_str());
}

void save(TCanvas &canvas, const Path &base,
          const std::vector<TObject *> &objects, const char *definition)
{
  lfmcplot::finish(canvas);
  canvas.SaveAs((base.string() + ".png").c_str());
  canvas.SaveAs((base.string() + ".pdf").c_str());
  for (const auto *extension : {".png", ".pdf"})
    if (std::filesystem::file_size(base.string() + extension) == 0)
      throw std::runtime_error("Empty figure: " + base.string() + extension);
  TFile file((base.string() + ".root").c_str(), "RECREATE");
  if (file.IsZombie() || !file.IsWritable())
    throw std::runtime_error("Cannot create ROOT figure: " + base.string());
  TNamed("definition", definition).Write();
  TNamed("sample", "Run 29 combined nominal").Write();
  for (auto *object : objects)
    if (object->Write() <= 0) throw std::runtime_error("Cannot save plot object: " + base.string());
  if (canvas.Write("canvas") <= 0 || file.TestBit(TFile::kWriteError))
    throw std::runtime_error("Cannot save ROOT figure: " + base.string());
  file.Close();
  if (file.TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot close ROOT figure: " + base.string());
}

struct Weight
{
  double sum = 0., squares = 0.;
  long long raw = 0;
  void add(const Weight &w)
  {
    sum += w.sum;
    squares += w.squares;
    raw += w.raw;
  }
};

struct Side
{
  std::string region, state;
  int jet, v0;
  bool passes(const Threshold &cut) const { return state == "selected" && jet_edges.at(jet) >= cut.pt; }
};

struct Response
{
  std::string species;
  Side truth, reco;
  Weight count;
};

bool cone(const std::string &region)
{
  return region == "JC" || region == "PC+" || region == "PC-";
}

Side side(const Row &row, const std::string &prefix, bool reconstruction)
{
  const auto token = [&](const char *field) -> const std::string & { return row.at(prefix + field); };
  Side result{token("_region"), token("_jet_state"), as_int(token("_jet_bin")), as_int(token("_v0_bin"))};
  const auto &state = result.state;
  const auto &region = result.region;
  const bool lost = reconstruction && region == "lost_candidate";
  const bool feed_in = !reconstruction && (region=="outside_z" || region=="outside_eta");
  if (result.jet < -1 || result.jet >= static_cast<int>(jet_edges.size()) ||
      result.v0 < -1 || result.v0 >= n_v0 ||
      (state != "selected" && state != "underthreshold" && state != "dropped_eta" &&
       state != "dropped_overlap" && state != "lost_jet") ||
      (state == "selected" && result.jet <= 0) ||
      (state == "lost_jet" && result.jet != -1) ||
      (feed_in && result.v0>=0) ||
      (!lost && !feed_in && ((state == "selected" && !cone(region) && region != "outcone") ||
                 (state != "selected" && region != state && region != "no_jet"))) ||
      (lost && result.v0 >= 0))
    throw std::invalid_argument("Invalid " + prefix + " response phase-space category");
  if (result.jet >= 0)
  {
    const double low = read_number(row, prefix + "_jet_low");
    const double high = read_number(row, prefix + "_jet_high");
    const auto index = static_cast<std::size_t>(result.jet);
    const bool last = index + 1 == jet_edges.size();
    if (low != jet_edges[index] ||
        (last ? high != std::numeric_limits<double>::infinity() : high != jet_edges[index + 1]))
      throw std::invalid_argument("Unexpected jet pT axis in response");
  }
  return result;
}

std::vector<Response> read_response(const Path &path)
{
  std::vector<Response> result;
  for (const auto &r : read_csv(path.string(), {
      "sample", "fold", "species", "truth_region", "truth_jet_state", "truth_jet_bin", "truth_jet_low",
      "truth_jet_high", "truth_v0_bin", "reco_region", "reco_jet_state", "reco_jet_bin", "reco_jet_low",
      "reco_jet_high", "reco_v0_bin", "raw", "sumw", "sumw2"}))
  {
    if (r.at("sample") != "nominal" || r.at("fold") != "all") continue;
    const auto &name = r.at("species");
    if (std::none_of(species.begin(), species.end(), [&](const Species &s) { return s.name == name; }))
      throw std::invalid_argument("Unknown response particle " + name);
    std::size_t parsed = 0;
    const auto &token = r.at("raw");
    const auto raw = std::stoll(token, &parsed);
    const auto weight = read_number(r, "sumw"), variance = read_number(r, "sumw2");
    if (parsed != token.size() || raw <= 0 || !positive(weight) || !positive(variance))
      throw std::invalid_argument("Invalid weighted response entry");
    result.push_back({name, side(r, "truth", false), side(r, "reco", true), {weight, variance, raw}});
  }
  if (result.empty()) throw std::runtime_error("No nominal/all response rows");
  return result;
}

struct Matrix
{
  std::string key, title;
  Fields truth, reco;
  std::map<std::pair<int, int>, Weight> bins;
  std::map<int, Weight> columns;

  void add(int x, int y, const Weight &weight)
  {
    truth.at(x);
    reco.at(y);
    bins[{x, y}].add(weight);
    columns[x].add(weight);
  }
};

int lost_jet_group(const Side &s)
{
  if (s.state == "selected" || s.state == "underthreshold") return 0;
  return s.state == "lost_jet" ? 2 : 1;
}

int cone_name(const Side &s)
{
  return std::find(cones.begin(), cones.end(), s.region) - cones.begin();
}

std::array<Matrix, 3> project(const std::vector<Response> &rows, const Threshold &cut,
                              const std::string &name)
{
  Matrix v0{"v0_pt", "V^{0} p_{T}", {}, {}, {}, {}};
  for (int i = 0; i < n_v0; ++i)
  {
    const auto bin = interval(v0_edges[i], v0_edges[i + 1]);
    v0.truth.push_back(bin);
    v0.reco.push_back(bin);
  }
  v0.truth.push_back("Feed-in");
  v0.reco.insert(v0.reco.end(), {"Out p_{T}", "Out cone", "Lost jet", "Lost V^{0}"});

  Matrix jet{"jet_pt", "Reference jet p_{T}", {}, {}, {}, {}};
  const int first_jet = cut.pt == 5 ? 1 : 2;
  for (std::size_t i = first_jet; i < jet_edges.size(); ++i)
  {
    const std::string bin = i + 1 < jet_edges.size() ? interval(jet_edges[i], jet_edges[i + 1]) : ">100";
    jet.truth.push_back(bin);
    jet.reco.push_back(bin);
  }
  const int jet_bin_count = jet.truth.size();
  jet.truth.insert(jet.truth.end(), {"Below cut", "Jet rejected", "No jet"});
  jet.reco.insert(jet.reco.end(), {"Below cut", "Jet rejected", "No jet"});

  Matrix region{"cone", "Cone assignment", {"JC", "PC+", "PC-", "Out"}, {"JC", "PC+", "PC-", "Out"}, {}, {}};
  region.truth.insert(region.truth.end(), {"Below jet cut", "Jet rejected", "No jet", "Out z", "Out #eta"});
  region.reco.insert(region.reco.end(), {"Below jet cut", "Jet rejected", "No jet", "Lost V^{0}"});

  for (const auto &row : rows)
  {
    if (name != "combined" && row.species != name) continue;
    const auto &t = row.truth, &r = row.reco;
    if (t.v0 < 0 && r.v0 < 0) continue;
    const bool tx = t.passes(cut), ry = r.passes(cut);
    if (!tx && !ry) continue;
    const bool lost = r.region == "lost_candidate";
    const bool t_cone = tx && cone(t.region), r_cone = ry && !lost && cone(r.region);
    // Keep the measured jet pT when only the V0 candidate was lost.
    jet.add(tx ? t.jet - first_jet : jet_bin_count + lost_jet_group(t),
            ry ? r.jet - first_jet : jet_bin_count + lost_jet_group(r), row.count);
    region.add(t.region=="outside_z" ? 7 : t.region=="outside_eta" ? 8 : tx ? cone_name(t) : 4 + lost_jet_group(t),
               lost ? 7 : ry ? cone_name(r) : 4 + lost_jet_group(r), row.count);
    const bool t_inside = t_cone && t.v0 >= 0, r_inside = r_cone && r.v0 >= 0;
    if (t_inside || r_inside)
    {
      int reco_bin = r.v0;
      if (lost) reco_bin = n_v0 + 3;
      else if (!ry) reco_bin = n_v0 + 2;
      else if (!r_cone) reco_bin = n_v0 + 1;
      else if (r.v0 < 0) reco_bin = n_v0;
      v0.add(t_inside ? t.v0 : n_v0, reco_bin, row.count);
    }
  }
  return {std::move(v0), std::move(jet), std::move(region)};
}

void draw_matrices(const Path &out, const Threshold &cut, const std::string &name,
                   const std::string &label_name, const std::array<Matrix, 3> &matrices,
                   std::vector<Row> &table)
{
  const auto basename = "response_" + cut.group + (name == "combined" ? "" : "_" + name);
  std::vector<std::unique_ptr<TH2D>> hists;
  TCanvas canvas(basename.c_str(), "", 1840, 760);
  canvas.Divide(3, 1, .002, .002);
  std::vector<TObject *> objects;
  for (std::size_t panel = 0; panel < matrices.size(); ++panel)
  {
    const auto &m = matrices[panel];
    const int nx = m.truth.size(), ny = m.reco.size();
    auto h = std::make_unique<TH2D>(m.key.c_str(), ";;", nx, 0., nx, ny, 0., ny);
    h->SetDirectory(nullptr);
    h->SetMarkerSize(.7);
    h->SetMinimum(0.);
    h->SetMaximum(1.);
    h->SetStats(false);
    for (int i = 0; i < nx; ++i) h->GetXaxis()->SetBinLabel(i + 1, m.truth[i].c_str());
    for (int i = 0; i < ny; ++i) h->GetYaxis()->SetBinLabel(i + 1, m.reco[i].c_str());
    h->GetXaxis()->LabelsOption("v");
    h->GetXaxis()->SetLabelSize(.033);
    h->GetYaxis()->SetLabelSize(.033);
    for (const auto &[key, w] : m.bins)
    {
      const auto [x, y] = key;
      const auto &total = m.columns.at(x);
      const double fraction = w.sum / total.sum;
      if (!std::isfinite(fraction) || fraction < 0. || fraction > 1. + 1.e-12)
        throw std::runtime_error("Invalid normalized response cell");
      h->SetBinContent(x + 1, y + 1, fraction);
      table.push_back({{"jet", cut.group}, {"species", name}, {"projection", m.key},
                       {"truth_index", std::to_string(x)}, {"truth", m.truth[x]},
                       {"reco_index", std::to_string(y)}, {"reco", m.reco[y]},
                       {"raw", std::to_string(w.raw)}, {"sumw", number(w.sum)}, {"sumw2", number(w.squares)},
                       {"truth_sumw", number(total.sum)}, {"column_fraction", number(fraction)}});
    }

    canvas.cd(panel + 1);
    gPad->SetMargin(.21, .17, .25, .29);
    gPad->SetTicks(1, 1);
    h->Draw("COLZ");
    // Only populated cells are labelled. Use high contrast at both ends of kBird.
    for (int x=0; x<nx; ++x) for (int y=0; y<ny; ++y)
    {
      const auto fraction=h->GetBinContent(x+1,y+1);
      if (!(fraction>0)) continue;
      TLatex cell; cell.SetTextFont(42); cell.SetTextAlign(22);
      cell.SetTextSize(.022); cell.SetTextColor(fraction<.35?kWhite:kBlack);
      cell.DrawLatex(x+.5,y+.5,fraction<.005?"<.01":Form("%.2f",fraction));
    }
    if(panel==0) lfmcplot::mark(.05,.961,.038);
    else if(panel==1) label(.08,.914,"Run 29, anti-k_{T}, R = 0.4",.036);
    else label(.05,.914,"Weighted truth-column fractions",.035);
    label(.21, .85, m.title, .041);
    label(.21, .80, threshold_label(cut) + "  |  " + label_name, .036);
    label(.21, .75, "|#eta_{jet}| #leq 0.7  |  Primary V^{0}", .032);
    label(.40, .026, panel == 2 ? "Truth cone" : "Truth p_{T} [GeV]", .034);
    TLatex y;
    y.SetNDC();
    y.SetTextFont(42);
    y.SetTextSize(.035);
    y.SetTextAngle(90.);
    y.DrawLatex(.04, .36, panel == 2 ? "Reco cone" : "Reco p_{T} [GeV]");
    if (m.bins.empty()) label(.40, .50, "No supported bins", .040);
    objects.push_back(h.get());
    hists.push_back(std::move(h));
  }
  save(canvas, out / basename, objects,
       "Population weighted by the generator sample cross section divided by its input event count. "
       "x=truth, y=reconstruction. Each populated truth column is normalized to unity. "
       "Jet and cone projections use matched primary V0 mothers with at least one side passing "
       "the jet threshold and either side in the V0 pT axis. The V0 pT projection additionally requires "
       "an accepted cone and a V0 pT bin on at least one side. Jet migration is V0-mother-weighted. "
       "The stored reconstructed-jet branch omits pT below 5 GeV, so a missing reco jet can include that region.");
}

struct Point
{
  double x, dx, y, dy;
};
using Curves = std::array<std::vector<Point>, species.size()>;
using CurvesByScope = std::map<std::pair<std::string, std::string>, Curves>;
struct Controls
{
  CurvesByScope xi, primary, corrected;
};

Point read_point(const Row &row, double y, double dy = 0.)
{
  const int i = as_int(row.at("bin"));
  if (i < 0 || i >= n_v0 ||
      !(std::abs(read_number(row, "low") - v0_edges[i]) < 1.e-8 &&
        std::abs(read_number(row, "high") - v0_edges[i + 1]) < 1.e-8))
    throw std::runtime_error("Invalid analysis V0 pT bin");
  return {(v0_edges[i] + v0_edges[i + 1]) / 2., (v0_edges[i + 1] - v0_edges[i]) / 2., y, dy};
}

int particle(const std::string &name)
{
  const auto it = std::find_if(species.begin(), species.end(), [&](const Species &s) { return s.name == name; });
  return static_cast<int>(it - species.begin());
}

const Fields control_regions{"JC", "PC", "PC+", "PC-", "Inclusive"};

bool control_scope(const std::string &region, const std::string &jet)
{
  if (std::find(control_regions.begin(), control_regions.end(), region) == control_regions.end()) return false;
  if (region == "Inclusive") return jet == "all";
  return jet == "pt5_inf" || jet == "pt10_inf";
}

Controls controls(const Path &path)
{
  Controls out;
  std::set<std::tuple<std::string, std::string, int, int>> seen;
  for (const auto &r : read_csv(path.string(),
                               {"sample", "fold", "region", "jet", "species", "bin", "low", "high",
                                "T", "R", "XiCharged", "XiNeutral", "primary_bin_factor", "correction"}))
  {
    const auto &region = r.at("region"), &jet = r.at("jet");
    if (r.at("sample") != "nominal" || r.at("fold") != "all" || !control_scope(region, jet)) continue;
    const int s = particle(r.at("species"));
    if (s >= static_cast<int>(species.size())) continue;
    if (!seen.emplace(region, jet, s, as_int(r.at("bin"))).second)
      throw std::runtime_error("Duplicate nominal control bin");
    const double t = read_number(r, "T"), p = read_number(r, "R");
    const double x1 = read_number(r, "XiCharged"), x2 = read_number(r, "XiNeutral");
    if (!std::isfinite(t) || !std::isfinite(p) || !std::isfinite(x1) ||
        !std::isfinite(x2) || std::min({t, p, x1, x2}) < 0.)
      throw std::runtime_error("Invalid control-sample counts");
    const auto key = std::make_pair(region, jet);
    const double x = x1 + x2;
    if (s && positive(p + x))
      out.xi[key][s].push_back(read_point(r, x / (p + x)));
    if (positive(t) && positive(p))
    {
      const auto add = [&](CurvesByScope &target, const char *field, double calculated) {
        const auto recorded = read_number(r, field);
        if (!positive(recorded) || std::abs(recorded - calculated) > 3.e-5 * calculated)
          throw std::runtime_error(std::string("Inconsistent MC factor in ") + field);
        target[key][s].push_back(read_point(r, calculated));
      };
      add(out.primary, "primary_bin_factor", t / p);
      add(out.corrected, "correction", t / (p + x));
    }
  }
  if (seen.empty()) throw std::runtime_error("Missing combined nominal control counts");
  return out;
}

CurvesByScope closure(const Path &path)
{
  CurvesByScope out;
  std::set<std::tuple<std::string, int, int>> seen;
  for (const auto &r : read_csv(path.string(), {"sample", "fold", "region", "jet", "species", "bin",
                                                "low", "high", "fit_state", "closure_status",
                                                "T", "correction", "signal_err", "corrected_over_T"}))
  {
    const auto &jet = r.at("jet");
    if (r.at("sample") != "nominal" || r.at("fold") != "test" || r.at("region") != "JC" ||
        !control_scope("JC", jet)) continue;
    const int s = particle(r.at("species"));
    if (s >= static_cast<int>(species.size())) continue;
    if (!seen.emplace(jet, s, as_int(r.at("bin"))).second) throw std::runtime_error("Duplicate JC closure bin");
    if (r.at("fit_state") != "ok" || r.at("closure_status") != "ok") continue;
    const double t = read_number(r, "T"), c = read_number(r, "correction");
    const double v = read_number(r, "corrected_over_T"), e = read_number(r, "signal_err");
    if (!positive(t) || !positive(c) || !std::isfinite(v) || !positive(e))
      throw std::runtime_error("Invalid supported JC closure bin");
    out[{"JC", jet}][s].push_back(read_point(r, v, c * e / t));
  }
  if (seen.empty()) throw std::runtime_error("Missing nominal/test JC fit closure rows");
  return out;
}

void draw_curves(const Path &out, const std::string &name, const std::string &title,
                 const std::string &y_title, const std::string &note, const Curves &curves,
                 bool fraction = false, bool fitted_closure = false)
{
  std::vector<std::unique_ptr<TGraphErrors>> graphs;
  TCanvas canvas(name.c_str(), "", 1160, 820);
  canvas.SetMargin(.16, .05, .16, .055);
  canvas.SetTicks(1, 1);
  double bottom = 0., top = fitted_closure ? 1.0 : 0.;
  for (const auto &points : curves)
    for (const auto &p : points)
    {
      bottom = std::min(bottom, p.y - p.dy);
      top = std::max(top, p.y + p.dy);
    }
  const double delta = top > bottom ? top - bottom : 1.;
  auto *frame = canvas.DrawFrame(v0_edges.front(), bottom - (bottom < 0. ? .06 * delta : 0.),
                                v0_edges.back(), top + .56 * delta);
  frame->SetTitle((";V^{0} p_{T} [GeV];" + y_title).c_str());
  frame->GetYaxis()->SetTitleOffset(1.10);
  lfmcplot::mark(.19,.89,.042);
  label(.19,.767,title,.033);
  label(.19,.714,note,.028);
  frame->GetXaxis()->SetTitleOffset(1.17);
  frame->GetYaxis()->SetMaxDigits(4);
  if (fitted_closure)
  {
    auto *reference = new TLine(v0_edges.front(), 1., v0_edges.back(), 1.);
    reference->SetBit(TObject::kCanDelete);
    reference->SetLineStyle(2);
    reference->SetLineColor(kGray + 2);
    reference->Draw();
  }

  auto *legend = new TLegend(.61, .80, .933, .927);
  legend->SetNColumns(3);
  legend->SetBit(TObject::kCanDelete);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(.038);
  std::vector<TObject *> objects;
  for (std::size_t i = 0; i < curves.size(); ++i)
  {
    if (curves[i].empty()) continue;
    const auto &info = species[i];
    auto graph = std::make_unique<TGraphErrors>();
    graph->SetName(info.name.c_str());
    graph->SetMarkerColor(info.color);
    graph->SetLineColor(info.color);
    graph->SetMarkerStyle(info.marker);
    graph->SetMarkerSize(1.16);
    graph->SetLineWidth(2);
    for (std::size_t j = 0; j < curves[i].size(); ++j)
    {
      const auto &p = curves[i][j];
      graph->SetPoint(j, p.x, p.y);
      graph->SetPointError(j, p.dx, p.dy);
    }
    graph->Draw("P SAME");
    legend->AddEntry(graph.get(), info.label.c_str(), "p");
    objects.push_back(graph.get());
    graphs.push_back(std::move(graph));
  }
  if (graphs.empty()) label(.41, .49, "No supported bins", .045);
  else legend->Draw();
  save(canvas, out / name, objects, note.c_str());
}

const Curves &lookup(const CurvesByScope &curves, const std::string &region, const std::string &jet)
{
  static const Curves empty;
  const auto it = curves.find({region, jet});
  return it == curves.end() ? empty : it->second;
}

void draw_controls(const Controls &sets, const CurvesByScope &fits, const Path &out)
{
  for (const auto &r : control_regions)
  {
    const auto title = r == "Inclusive" ? "Inclusive BC=0" : r == "PC" ? "Pooled perpendicular cones" : r;
    const auto id = r == "PC+" ? "PCplus" : r == "PC-" ? "PCminus" : r;
    for (const auto &cut : thresholds)
    {
      if (r == "Inclusive" && cut.pt != 5) continue;
      const auto jet = r == "Inclusive" ? "all" : cut.group;
      const auto name = jet == "all" ? title : title + "  |  " + threshold_label(cut);
      const auto base = id + "_" + jet;
      draw_curves(out, "xi_fraction_" + base, "#Xi feed-down in " + name, "#Xi / (primary + #Xi)",
                  "Run 29 MC nominal | Weighted central values",
                  lookup(sets.xi, r, jet), true);
      draw_curves(out, "primary_factor_" + base, "Primary reconstruction correction | " + name, "T / R",
                  "Run 29 MC nominal | Weighted central values",
                  lookup(sets.primary, r, jet));
      draw_curves(out, "correction_factor_" + base, "MC correction factor | " + name, "T / (R + #Xi)",
                  "Run 29 MC nominal | Weighted central values",
                  lookup(sets.corrected, r, jet));
    }
  }
  for (const auto &cut : thresholds)
    draw_curves(out, "jc_fit_closure_" + cut.group,
                "Jet-cone closure by species  |  " + threshold_label(cut), "Corrected fitted yield / Truth",
                "Run 29 MC nominal | Test-fold fit errors, train-fold correction",
                lookup(fits, "JC", cut.group), false, true);
}
}

int main(int argc, char **argv)
{
  if (argc != 3)
  {
    std::cerr << "Usage: control_panels TABLES OUTPUT\n";
    return 2;
  }
  try
  {
    const Path tables(argv[1]), output(argv[2]);
    const auto rows = read_response(tables / "joint_response.csv");
    std::filesystem::create_directories(output);
    lfmcplot::init();
    gStyle->SetPalette(kBird);
    gStyle->SetPaintTextFormat(".2f");
    std::vector<Row> projections;
    for (const auto &cut : thresholds)
    {
      draw_matrices(output, cut, "combined", "Combined species", project(rows, cut, "combined"), projections);
      for (const auto &s : species)
        draw_matrices(output, cut, s.name, s.label, project(rows, cut, s.name), projections);
    }
    write_csv((output / "response_projections.csv").string(),
              {"jet", "species", "projection", "truth_index", "truth", "reco_index", "reco",
               "raw", "sumw", "sumw2", "truth_sumw", "column_fraction"}, projections);
    const auto sets = controls(tables / "bins.csv");
    const auto fits = closure(tables / "fit_closure.csv");
    draw_controls(sets, fits, output);
  }
  catch (const std::exception &e)
  {
    std::cerr << "control_panels: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
