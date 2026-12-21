// Individual cone efficiency and truth primary-vertex diagnostic figures.
#include "efficiency_grid.C"

#include <iostream>
#include <map>
#include <set>
#include <tuple>

namespace lfjet_cone_plots
{
using lfjet_grid::Estimate;
using lfjet_grid::Panel;
using lfjet_grid::bins;
using lfjet_grid::definitions;
using lfjet_grid::edges;
using lfjet_grid::metrics;
using lfjet_grid::title;
using lfmc::Row;
namespace fs = std::filesystem;

struct Cone
{
  const char *name;
  const char *filename;
  const char *heading;
};
const std::array<Cone, 4> cones{{
    {"JC", "JC", "Jet cone (JC)"},
    {"PC+", "PCplus", "Perpendicular cone PC+"},
    {"PC-", "PCminus", "Perpendicular cone PC-"},
    {"Inclusive", "Inclusive", "Inclusive V^{0}"}}};
const std::array<const char *, 3> names{{"Lambda", "Kshort", "LambdaBar"}};
const std::array<const char *, 3> labels{{"#Lambda", "K_{S}^{0}", "#bar{#Lambda}"}};

using Efficiency = std::map<std::string, std::array<Panel, 3>>;

bool in_scope(const Row &row, const std::string &sample, const std::string &jet)
{
  if (row.at("sample") != sample || row.at("fold") != "all") return false;
  const auto &region = row.at("region");
  if (std::none_of(cones.begin(), cones.end(), [&](const Cone &cone) { return region == cone.name; }))
    return false;
  return row.at("jet") == (region == "Inclusive" ? "all" : jet);
}

Efficiency read_efficiency(const fs::path &path, const std::string &sample, const std::string &jet)
{
  lfmc::Fields fields{"sample", "fold", "species", "region", "jet", "bin", "low", "high"};
  for (const auto &metric : definitions)
  {
    for (const auto *field : {metric.field, metric.numerator, metric.denominator})
      fields.push_back(field);
    fields.push_back(std::string("sumw2_") + metric.denominator);
  }
  Efficiency data;
  std::set<std::tuple<std::string, std::string, int>> seen;
  for (const auto &row : lfmc::read_csv(path.string(), fields))
  {
    if (!in_scope(row, sample, jet)) continue;
    const auto &species = row.at("species"), &region = row.at("region");
    if (species != names[0] && species != names[1]) continue;
    const int bin = lfmc::as_int(row.at("bin"));
    if (bin < 0 || static_cast<std::size_t>(bin) >= bins || !seen.emplace(region, species, bin).second)
      throw std::runtime_error("Invalid or duplicate efficiency bin in " + path.string());
    const double lo = lfmc::as_double(row.at("low")), hi = lfmc::as_double(row.at("high"));
    if (!(std::abs(lo - edges[bin]) < 1.e-8 && std::abs(hi - edges[bin + 1]) < 1.e-8))
      throw std::runtime_error("Incorrect V0 pT bin edges in " + path.string());
    for (std::size_t metric = 0; metric < metrics; ++metric)
      data[region][species == names[0] ? 0 : 1][bin][metric] = lfjet_grid::read_efficiency(row, definitions[metric]);
  }
  for (auto &[region, panels] : data)
    for (std::size_t bin = 0; bin < bins; ++bin)
      for (std::size_t metric = 0; metric < metrics; ++metric)
      {
        const auto &num = panels[0][bin][metric], &den = panels[1][bin][metric];
        if (!num.valid() || !den.valid() || den.value <= 0.) continue;
        const double ratio = num.value / den.value;
        if (std::isfinite(ratio)) panels[2][bin][metric].value = ratio;
      }
  if (data.empty()) throw std::runtime_error("No all-fold efficiency rows for " + sample + "/" + jet);
  return data;
}

void save(TCanvas &canvas, const fs::path &base)
{
  lfjet_grid::save_picture(canvas, base.string() + ".png");
  lfjet_grid::save_picture(canvas, base.string() + ".pdf");
  TFile root_file((base.string() + ".root").c_str(), "RECREATE");
  if (root_file.IsZombie() || canvas.Write() <= 0)
    throw std::runtime_error("Could not write " + base.string() + ".root");
}

std::string subtitle(const Cone &cone, const std::string &jet)
{
  return std::string(cone.heading) + (std::string(cone.name) == "Inclusive" ? "" : "  #upoint  " + lfjet_grid::jet_label(jet));
}

void efficiency_plot(const fs::path &out, const Cone &cone, const std::string &jet,
                     const std::array<Panel, 3> &data)
{
  const auto name = std::string("efficiency_") + cone.filename;
  TCanvas canvas(name.c_str(), "", 1680, 945);
  canvas.SetCanvasSize(1680, 945);
  title(.035, .944, "sPHENIX Internal", .023, kGray + 3, 62);
  lfjet_grid::legend(canvas);
  title(.035, .884, subtitle(cone, jet), .035, kBlack, 62);
  title(.035, .048, "Run 29 MDC2 p+p   #upoint   anti-k_{T}, R = 0.4", .021, kGray + 2);
  title(.965, .048, "Efficiencies 68% weighted intervals   #upoint   Ratios central only", .02, kGray + 2, 42, 31);
  double maximum = 1.2;
  for (const auto &bin : data[2])
    for (const auto &point : bin)
      if (point.valid()) maximum = std::max(maximum, point.value);

  for (std::size_t i = 0; i < data.size(); ++i)
  {
    canvas.cd();
    const double x = .029 + .320 * i;
    title(x + .047, .79, lfjet_grid::row_labels[i], .034, kBlack, 62);
    const auto panel_name = name + "_" + lfjet_grid::species[i];
    auto *pad = new TPad(panel_name.c_str(), "", x, .1, x + .309, .765);
    pad->SetBit(TObject::kCanDelete);
    pad->Draw();
    lfjet_grid::draw_panel(*pad, data[i], i == 2, i == 2 ? maximum * 1.16 : 1.04, true, true, true);
  }
  save(canvas, out / name);
}

struct ZCounts
{
  double total = 0., selected = 0., selected_inside = 0., pair = 0., pair_inside = 0., variance = 0.;
};

using ZBin = std::pair<double, double>;
using ZSeries = std::map<ZBin, ZCounts>;
using ZCones = std::map<std::string, std::array<ZSeries, 3>>;

ZCones read_pvz(const fs::path &path, const std::string &sample, const std::string &jet)
{
  const lfmc::Fields fields{"sample", "fold", "species", "region", "jet", "z_low", "z_high", "bin",
                            "T", "F", "K", "Pair", "M", "sumw2_T"};
  ZCones data;
  std::set<std::tuple<std::string, std::string, double, double, int>> seen;
  for (const auto &row : lfmc::read_csv(path.string(), fields))
  {
    if (!in_scope(row, sample, jet)) continue;
    const auto &region = row.at("region"), &species = row.at("species");
    const auto match = std::find_if(names.begin(), names.end(), [&](const char *name) { return species == name; });
    if (match == names.end()) continue;
    const double lo = lfmc::as_double(row.at("z_low")), hi = lfmc::as_double(row.at("z_high"));
    const int b = lfmc::as_int(row.at("bin"));
    if (!(std::isfinite(lo) && std::isfinite(hi) && lo < hi && b >= 0 && static_cast<std::size_t>(b) < bins) ||
        !seen.emplace(region, species, lo, hi, b).second)
      throw std::runtime_error("Invalid or duplicate truth PV z and V0 pT bin in " + path.string());

    const auto number = [&](const char *field) {
      const double amount = lfmc::as_double(row.at(field));
      if (!std::isfinite(amount) || amount < 0.) throw std::runtime_error("Invalid weighted count in " + std::string(field));
      return amount;
    };
    auto &sum = data[region][match - names.begin()][{lo, hi}];
    sum.total += number("T");
    sum.selected += number("F");
    sum.selected_inside += number("K");
    sum.pair += number("Pair");
    sum.pair_inside += number("M");
    sum.variance += number("sumw2_T");
  }
  for (const auto &[region, species] : data)
    for (const auto &series : species)
    {
      double end = -std::numeric_limits<double>::infinity();
      for (const auto &[bin, _] : series)
      {
        if (bin.first + 1.e-8 < end) throw std::runtime_error("Overlapping truth PV z bins in " + region);
        end = bin.second;
      }
    }
  return data;
}

Estimate outside(const ZCounts &count, bool fraction)
{
  if (count.total <= 0.) return {};
  const auto nonnegative_difference = [](double first, double second) {
    if (second > first + 1.e-9 * std::max(first, 1.))
      throw std::runtime_error("Outside-acceptance count has inconsistent nested selections");
    return std::max(0., first - second);
  };
  if (!fraction) return {nonnegative_difference(count.pair, count.pair_inside), lfjet_grid::nan, lfjet_grid::nan};
  const double v = nonnegative_difference(count.selected, count.selected_inside);
  const Row ratio{{"fraction", lfmc::number(v / count.total)}, {"outside", lfmc::number(v)},
                  {"T", lfmc::number(count.total)}, {"sumw2_T", lfmc::number(count.variance)}};
  return lfjet_grid::read_efficiency(ratio, {"fraction", "fraction", "outside", "T", "", "", 0});
}

void pvz_panel(TPad &pad, const std::array<ZSeries, 3> &data, bool fraction)
{
  pad.cd();
  pad.SetLeftMargin(.17);
  pad.SetRightMargin(.065);
  pad.SetTopMargin(.11);
  pad.SetBottomMargin(.155);
  pad.SetTicks(1, 1);
  double lo = std::numeric_limits<double>::infinity(), hi = -lo, top = 0.;
  for (const auto &series : data)
    for (const auto &[z, count] : series)
    {
      lo = std::min(lo, z.first);
      hi = std::max(hi, z.second);
      const auto p = outside(count, fraction);
      if (p.valid()) top = std::max(top, std::isfinite(p.high) ? p.high : p.value);
    }
  if (lo >= hi) { lo = -10.; hi = 10.; }
  auto *frame = pad.DrawFrame(lo, 0., hi, fraction ? std::max(.02, top * 1.34) : std::max(1., top * 1.34));
  frame->SetStats(false);
  auto *x = frame->GetXaxis(), *y = frame->GetYaxis();
  x->SetTitle("Truth V^{0} production z (cm)");
  y->SetTitle(fraction ? "(F #minus K) / T" : "Weighted pairs (Pair #minus M)");
  for (auto *axis : {x, y})
  {
    axis->SetLabelFont(42);
    axis->SetTitleFont(42);
    axis->SetLabelSize(.041);
    axis->SetTitleSize(.05);
  }
  y->SetTitleOffset(1.5);
  title(.17, .925, fraction ? "Selected V^{0} outside acceptance" : "Truth-matched pairs outside acceptance", .044, kBlack, 62);

  const std::array<const char *, 3> colors{{"#AA412D", "#197684", "#5943A1"}};
  auto *legend = new TLegend(.20, .80, .88, .87);
  legend->SetBit(TObject::kCanDelete);
  legend->SetFillStyle(0);
  legend->SetBorderSize(0);
  legend->SetNColumns(3);
  legend->SetTextSize(.039);
  bool supported = false;
  for (std::size_t s = 0; s < data.size(); ++s)
  {
    auto *graph = new TGraphAsymmErrors();
    graph->SetName(names[s]);
    graph->SetBit(TObject::kCanDelete);
    const int color = TColor::GetColor(colors[s]);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetMarkerStyle(20 + s);
    graph->SetMarkerSize(1.1);
    graph->SetLineWidth(2);
    for (const auto &[z, count] : data[s])
    {
      const auto estimate = outside(count, fraction);
      if (!estimate.valid()) continue;
      const int i = graph->GetN();
      const double dx = (z.second - z.first) / 2.;
      graph->SetPoint(i, z.first + dx, estimate.value);
      graph->SetPointError(i, dx, dx, std::isfinite(estimate.low) ? estimate.value - estimate.low : 0.,
                           std::isfinite(estimate.high) ? estimate.high - estimate.value : 0.);
    }
    if (graph->GetN())
    {
      supported = true;
      graph->Draw("PZ SAME");
      legend->AddEntry(graph, labels[s], "p");
    }
    else delete graph;
  }
  if (supported) legend->Draw();
  else
  {
    delete legend;
    title(.55, .51, "No supported truth vertex bins", .047, kGray + 2, 42, 22);
  }
}

void pvz_plot(const fs::path &out, const Cone &cone, const std::string &jet, const std::array<ZSeries, 3> &data)
{
  const auto name = std::string("pvz_") + cone.filename;
  TCanvas canvas(name.c_str(), "", 1680, 945);
  canvas.SetCanvasSize(1680, 945);
  title(.04, .949, "sPHENIX Internal", .025, kGray + 3, 62);
  title(.04, .89, "Outside-acceptance contributions  |  " + subtitle(cone, jet), .038, kBlack, 62);
  title(.04, .047, "Run 29 MC   #upoint   Summed over V^{0} p_{T} bins   #upoint   68% weighted intervals shown for the fraction", .021, kGray + 2);
  for (int i = 0; i < 2; ++i)
  {
    canvas.cd();
    const double x = .024 + i * .486;
    auto *pad = new TPad((name + (i == 0 ? "_fraction" : "_pairs")).c_str(), "", x, .115, x + .484, .848);
    pad->SetBit(TObject::kCanDelete);
    pad->Draw();
    pvz_panel(*pad, data, i == 0);
  }
  save(canvas, out / name);
}
}

void efficiency_by_cone(const char *tables, const char *out, const char *sample = "nominal", const char *jet = "pt5_inf")
{
  using namespace lfjet_cone_plots;
  if (!tables || !*tables || !out || !*out || !sample || !*sample || !jet || !*jet)
    throw std::invalid_argument("Provide tables, output, sample, and jet interval");
  lfjet_grid::jet_label(jet);
  const fs::path input(tables), output(out);
  const auto table = fs::is_directory(input) ? input / "bins.csv" : input;
  const auto efficiency = read_efficiency(table, sample, jet);
  const auto vertex_table = table.parent_path() / "pvz_counts.csv";
  ZCones vertex;
  if (fs::exists(vertex_table)) vertex = read_pvz(vertex_table, sample, jet);
  else std::cout << "No " << vertex_table << ". Writing only the cone efficiency figures.\n";
  fs::create_directories(output);
  for (const auto &cone : cones)
  {
    const auto e = efficiency.find(cone.name);
    if (e != efficiency.end()) efficiency_plot(output, cone, jet, e->second);
    const auto z = vertex.find(cone.name);
    if (z != vertex.end()) pvz_plot(output, cone, jet, z->second);
  }
}
