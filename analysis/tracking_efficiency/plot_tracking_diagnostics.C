// ROOT 6, C++17. Read the small diagnostics table, never the original DSTs.
// root -l -b -q 'plot_tracking_diagnostics.C("OUTPUT","JC","pt5_inf",0)'
// The last argument selects a V0 pT bin (0..7) or -1 for the integrated sample.
#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraphAsymmErrors.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMarker.h>
#include <TPad.h>
#include <TH1.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace lfjet_tracking_plots
{
namespace fs = std::filesystem;
using std::string;

constexpr double edges[]{.5, .8, 1.1, 1.4, 1.8, 2.2, 3., 4., 5.};
const string ids[]{"Lambda", "LambdaBar", "Kshort"};
const string labels[]{"#Lambda", "#bar{#Lambda}", "K_{S}^{0}"};
const string daughters[][2]{{"p", "#pi^{-}"}, {"#bar{p}", "#pi^{+}"}, {"#pi^{+}", "#pi^{-}"}};
const string outcomes[]{"Neither linked", "First only", "Second only", "Shared ID only",
                        "Failed weight cut", "Pair passes", "Missing record"};
const char *const colors[]{"#CED7DD", "#2E6FA7", "#DB8037", "#775EA0", "#B73F4F", "#167A64", "#3A424A"};

struct Row
{
  double lo{}, hi{}, a{}, count[7]{}, a2{};
  double m() const { return count[5]; }
};
using Series = std::map<double, Row>;
using Key = std::tuple<string, string, int, string>;
using Table = std::map<Key, Series>;

std::vector<string> split(const string &line)
{
  std::vector<string> cells;
  std::istringstream stream(line);
  for (string cell; std::getline(stream, cell, ',');) cells.push_back(cell);
  return cells;
}

Table read(const fs::path &file, const string &region, const string &jet, int focus, bool joint = false)
{
  std::ifstream in(file);
  string line;
  if (!std::getline(in, line)) throw std::runtime_error("Cannot read " + file.string());
  if (!line.empty() && line.back() == '\r') line.pop_back();
  std::map<string, size_t> col;
  for (const auto &field : split(line)) col.emplace(field, col.size());
  Table table;
  while (std::getline(in, line))
  {
    // Skip unused samples before tokenizing each record.
    if (line.empty() || (col.at("sample") == 0 && line.compare(0,4,"raw,") && line.compare(0,9,"weighted,"))) continue;
    const auto fields = split(line);
    const auto field = [&](const string &s) -> const string & { return fields.at(col.at(s)); };
    if (field("region") != region || field("jet") != jet) continue;
    if (field("sample") != "raw" && field("sample") != "weighted") continue;
    const int bin = std::stoi(field("bin"));
    if (bin != focus && (joint || field("axis") != "total")) continue;
    const auto number = [&](const string &key) {
      double x = std::stod(field(key));
      if (!std::isfinite(x) || x < 0.) throw std::runtime_error("Invalid " + key + " in " + file.string());
      return x;
    };
    Row r{number(joint ? "second_pt_lo" : "low"), number(joint ? "second_pt_hi" : "high"), number("A"),
          {number("none"), number("first_only"), number("second_only"), number("shared_only"),
           number("weak"), number("M"), number("missing")}, number("sumw2_A")};
    double sum = 0.;
    for (auto count : r.count) sum += count;
    if (std::abs(sum - r.a) > 1.e-7 * std::max(1., r.a) || (r.a > 0. && r.a2 == 0.))
      throw std::runtime_error("Inconsistent exclusive counts or sumw2 in " + line);
    const string axis = joint ? std::to_string(number("r_lo")) : field("axis");
    if (!table[{field("sample"), field("species"), bin, axis}].emplace(r.lo, r).second)
      throw std::runtime_error("Duplicate tracking diagnostic row " + line);
  }
  if (in.bad() || table.empty()) throw std::runtime_error("No usable tracking rows for " + region + "/" + jet);
  return table;
}

string fixed(double n, int decimals = 1)
{
  std::ostringstream out;
  out << std::fixed << std::setprecision(decimals) << n;
  return out.str();
}

string edge(double n)
{
  std::ostringstream out;
  out << std::setprecision(4) << n;
  return out.str();
}

string interval(int b)
{
  return fixed(edges[b < 0 ? 0 : b]) + "-" + fixed(edges[b < 0 ? 8 : b + 1]);
}

int color(const char *hex) { return TColor::GetColor(hex); }
int blue() { return color("#195FA4"); }
int green() { return color("#10735E"); }
int red() { return color("#AE3428"); }
int ink() { return color("#172637"); }
int muted() { return color("#4A6073"); }

void text(double x, double y, const string &s, double size, int c, int align = 12, bool bold = false, double angle = 0.)
{
  TLatex label;
  label.SetNDC();
  label.SetTextFont(bold ? 62 : 42);
  label.SetTextSize(size);
  label.SetTextColor(c);
  label.SetTextAlign(align);
  label.SetTextAngle(angle);
  label.DrawLatex(x, y, s.c_str());
}

void box(double left, double bottom, double right, double top, int fill)
{
  TBox item(left, bottom, right, top);
  item.SetFillColor(fill);
  item.SetLineWidth(0);
  item.DrawClone();
}

void key(double x, double y, const string &label, int c, int shape)
{
  TMarker dot(x, y, shape);
  dot.SetNDC();
  dot.SetMarkerColor(c);
  dot.SetMarkerSize(1.6);
  dot.DrawClone();
  text(x + .012, y, label, .022, ink());
}

void begin(TCanvas &canvas, const string &heading, const string &context)
{
  canvas.SetCanvasSize(1920, 1060);
  canvas.SetFillColor(kWhite);
  text(.035, .951, heading, .042, ink(), 12, true);
  text(.965, .954, "sPHENIX Internal   #upoint   Run 28 p+p MC", .024, muted(), 32);
  text(.036, .895, context, .026, muted());
}

void save(TCanvas &canvas, const fs::path &base)
{
  canvas.Modified();
  canvas.Update();
  for (const auto &ext : {".png", ".pdf"})
  {
    const string path = base.string() + ext;
    canvas.Print(path.c_str());
    if (!fs::is_regular_file(path) || fs::file_size(path) == 0)
      throw std::runtime_error("Tracking plot write failed for " + path);
  }
}

double left(int i) { return .018 + i * .326; }
double middle(int i) { return left(i) + .155; }

void panel(TCanvas &canvas, int i, double lo, double hi, double xmin, double xmax, double ymax,
           const string &ylabel, bool show_ticks, const string &xtitle = "")
{
  canvas.cd();
  auto *pad = new TPad((string(canvas.GetName()) + "_" + std::to_string(i) + "_" + edge(lo)).c_str(),
                       "", left(i), lo, left(i) + .31, hi);
  pad->SetBit(TObject::kCanDelete);
  pad->SetLeftMargin(.164);
  pad->SetRightMargin(.039);
  pad->SetTopMargin(.046);
  pad->SetBottomMargin(show_ticks ? .17 : .045);
  pad->SetTicks(1, 1);
  pad->Draw();
  pad->cd();
  auto *frame = pad->DrawFrame(xmin, 0., xmax, ymax);
  frame->SetStats(false);
  frame->SetTitle("");
  frame->GetXaxis()->SetTitle(xtitle.c_str());
  frame->GetYaxis()->SetTitle(ylabel.c_str());
  for (auto *axis : {frame->GetXaxis(), frame->GetYaxis()})
  {
    axis->SetLabelFont(43);
    axis->SetTitleFont(43);
    axis->SetLabelSize(21);
    axis->SetTitleSize(24);
    axis->SetTitleOffset(1.16);
    axis->SetNdivisions(505);
    axis->CenterTitle();
  }
  if (show_ticks) frame->GetXaxis()->SetNdivisions(507);
  else
  {
    frame->GetXaxis()->SetLabelSize(0);
    frame->GetXaxis()->SetNdivisions(-std::lround(xmax - xmin));
  }
}

void tick(int h, int b, int n, double y, const string &s)
{
  text(left(h) + .31 * (.164 + .797 * (b + .5) / n), y, s, .018, ink(), 32, false, 53.);
}

string decay(int h)
{
  return labels[h] + " #rightarrow " + daughters[h][0] + " " + daughters[h][1];
}

Row total(const Table &table, const string &sample, int h, int bin)
{
  return table.at({sample, ids[h], bin, "total"}).begin()->second;
}

// Denominator A contains both truth daughters in acceptance, once per mother.
// Missing lookup rows are separate from daughters with an explicit empty link.
void plot_stack(const Table &table, const fs::path &out, const string &scope, const string &sample)
{
  const bool raw = sample == "raw";
  TCanvas page("tracking_stack", "", 1920, 1060);
  begin(page, "Outcomes for accepted truth decays", scope + (raw ? "   #upoint   Raw counts" : "   #upoint   Cross-section weighted"));
  const double x[]{.036,.183,.299,.435,.575,.732,.848};
  for (int c = 0; c < 7; ++c)
  {
    box(x[c], .819, x[c]+.012, .839, color(colors[c]));
    text(x[c]+.017, .829, outcomes[c], .022, ink());
  }
  for (int h = 0; h < 3; ++h)
  {
    page.cd();
    text(middle(h), .747, decay(h), .036, ink(), 22, true);
    panel(page, h, .18, .705, 0., 8., 100., "Fraction of accepted decays (%)", false);
    for (int b = 0; b < 8; ++b)
    {
      const auto &r = total(table, sample, h, b);
      if (r.a <= 0.) continue;
      double y = 0.;
      for (int c : {5, 4, 3, 1, 2, 0, 6})
      {
        const double next = y + 100. * r.count[c] / r.a;
        if (next > y) box(b + .10, y, b + .90, next, color(colors[c]));
        y = next;
      }
    }
    page.cd();
    for (int b = 0; b < 8; ++b) tick(h, b, 8, .187, interval(b));
  }
  text(.5, .092, "Truth V^{0} p_{T} (GeV/#it{c})", .026, ink(), 22);
  text(.035, .036, "Daughter order follows each decay label. A passing pair has two distinct track IDs with more than 15 contributing clusters each.", .022, muted());
  save(page, out / ("pair_outcomes_" + sample));
}

void counts(const Table &table, const fs::path &out, const string &scope, int b, const string &suffix)
{
  TCanvas page("tracking_counts", "", 1920, 1060);
  begin(page, "Where the track pair is lost", scope);
  key(.038, .828, "Raw fraction", blue(), 20);
  key(.231, .828, "Weighted fraction", red(), 21);
  text(.965, .828, "N counts mothers before weighting", .022, muted(), 32);
  for (int h = 0; h < 3; ++h)
  {
    const auto &raw = total(table, "raw", h, b), &weighted = total(table, "weighted", h, b);
    const double x = left(h) + .011;
    text(middle(h), .741, decay(h), .036, ink(), 22, true);
    text(x, .668, "Outcome", .022, muted(), 12, true);
    text(x+.162, .668, "N", .022, muted(), 32, true);
    text(x+.226, .668, "Raw", .022, blue(), 32, true);
    text(x+.297, .668, "Weighted", .022, red(), 32, true);
    for (int k = 0; k < 7; ++k)
    {
      const int c = k < 5 ? k : (k == 5 ? 6 : 5);
      const double y = .610 - .064 * k;
      const bool pass = c == 5;
      const string label = (c == 1 || c == 2) ? daughters[h][c - 1] + " only" : outcomes[c];
      if (pass || k%2 == 0) box(x-.003,y-.028,x+.30,y+.028,pass ? color("#D8F0E7") : color("#F1F4F6"));
      text(x+.003, y, label, .022, pass ? green() : ink(), 12, pass);
      text(x+.162, y, fixed(raw.count[c],0), .022, ink(), 32, pass);
      for (int j : {0,1})
      {
        const auto &r = j ? weighted : raw;
        text(x + .226 + j*.071, y, r.a > 0. ? fixed(100.*r.count[c]/r.a,2)+"%" : "-", .022, j ? red() : blue(), 32, pass);
      }
    }
    const double neff = weighted.a2 > 0. ? weighted.a * weighted.a / weighted.a2 : 0.;
    text(x, .14, "Accepted   " + fixed(raw.a,0) + "    #upoint    Effective   " + fixed(neff), .023, ink(), 12, true);
  }
  text(.035, .076, "A link identifies a possible reconstructed track. Shared ID only means no two distinct tracks can be assigned.", .021, muted());
  text(.035, .034, "A distinct pair fails when either track has 15 or fewer contributing clusters. Effective counts use the weights of accepted mothers.", .021, muted());
  save(page, out / ("pair_counts_" + suffix));
}

// Weighted Wilson intervals use the denominator's effective count, as in the
// cone efficiency plots. Values are descriptive where very few entries dominate.
void efficiency(const Series &series, int c, int marker, bool scan)
{
  TGraphAsymmErrors points;
  int index = 0;
  for (const auto &[lo, r] : series)
  {
    const double x = scan ? lo : index + .5;
    ++index;
    if (r.a <= 0.) continue;
    const double p = std::min(1., r.m()/r.a);
    const double n = r.a * r.a / r.a2;
    const double mid = (n*p + .5)/(n + 1.);
    const double spread = std::sqrt(n*p*(1.-p) + .25)/(n + 1.);
    const int i = points.GetN();
    points.SetPoint(i, x, 100.*p);
    points.SetPointError(i, 0., 0., 100.*std::max(0., p-mid+spread), 100.*std::max(0., mid+spread-p));
  }
  if (!points.GetN()) return;
  points.SetMarkerColor(c);
  points.SetMarkerStyle(marker);
  points.SetMarkerSize(marker == 25 ? 1.8 : 1.3);
  points.SetLineColor(c);
  points.SetLineWidth(2);
  points.DrawClone(scan && index == points.GetN() ? "PL SAME" : "P SAME");
}

void profile(const Table &table, const fs::path &out, const string &scope, int b, const string &axis, const string &suffix)
{
  const bool weight = axis.find("weight") != string::npos;
  const bool radius = axis == "radius";
  const int role = axis.find("first") == 0 ? 0 : 1;
  const string heading = radius ? "Pair efficiency by decay radius" :
                        weight ? "Pair efficiency by maximum daughter match weight" :
                                 "Pair efficiency by truth daughter momentum";
  const string xlabel = radius ? "Truth decay radius (cm)" :
                       weight ? "Largest number of contributing clusters" :
                                "Truth daughter p_{T} (GeV/#it{c})";
  TCanvas page("tracking_profile", "", 1920, 1060);
  begin(page, heading, scope);
  key(.042, .832, "Top    " + string(weight ? "Linked" : "Accepted") + " mothers", color("#97BBD1"), 21);
  key(.295, .832, "Passing pairs", green(), 21);
  key(.535, .832, "Bottom    Raw efficiency", blue(), 20);
  key(.775, .832, "Weighted efficiency", red(), 25);
  for (int h=0; h<3; ++h)
  {
    page.cd();
    text(middle(h), .767, radius ? decay(h) : labels[h] + "   #upoint   " + daughters[h][role], .033, ink(), 22, true);
    const auto &raw = table.at({"raw",ids[h],b,axis});
    const auto &weighted = table.at({"weighted",ids[h],b,axis});
    if (raw.size()!=weighted.size()) throw std::runtime_error("Different profile axes for " + axis);
    double total_a = 0., total_m = 0., top = 0.;
    for (const auto &[lo,r] : raw)
    {
      if (weighted.at(lo).hi!=r.hi) throw std::runtime_error("Different profile bin edges");
      total_a += r.a;
      total_m += r.m();
    }
    for (const auto &[lo,r] : raw)
      top = std::max({top, total_a > 0. ? 100.*r.a/total_a : 0., total_m > 0. ? 100.*r.m()/total_m : 0.});
    panel(page, h, .488, .720, 0., raw.size(), std::max(10.,std::ceil(top*1.08/5.)*5.), "Raw share (%)", false);
    int i=0;
    for (const auto &[lo,r] : raw)
    {
      if (r.a > 0.) box(i+.07,0.,i+.50,100.*r.a/total_a,color("#97BBD1"));
      if (r.m() > 0.) box(i+.50,0.,i+.93,100.*r.m()/total_m,green());
      ++i;
    }
    panel(page, h, .19, .474, 0., raw.size(), 104., "Pair efficiency (%)", false);
    efficiency(weighted,red(),25,false);
    efficiency(raw,blue(),20,false);
    page.cd();
    i=0;
    for (const auto &[lo,r] : raw) tick(h,i++,raw.size(),.18,edge(lo) + (r.hi >= 1.e8 ? "+" : ""));
  }
  text(.5,.11,xlabel + "   #upoint   Lower bin edges",.024,ink(),22);
  text(.035,.074,weight ? "Only mothers with a link for the named daughter enter these plots. The maximum uses all its links. Passing still requires two distinct tracks."
                        : "Top distributions each sum to 100% across populated bins. The bottom panels divide passing pairs by accepted mothers in each bin.", .021, muted());
  text(.035,.033,"A passing pair requires two track IDs with weights > 15. Bars on the points show approximate 68% Wilson intervals. Empty denominators have no point.",.021,muted());
  save(page,out/(axis + "_" + suffix));
}

void scan(const Table &table, const fs::path &out, const string &scope, int b, const string &suffix)
{
  TCanvas page("tracking_scan","",1920,1060);
  begin(page,"Sensitivity to the minimum match weight",scope);
  key(.043,.828,"Raw pair efficiency",blue(),20);
  key(.280,.828,"Weighted pair efficiency",red(),25);
  text(.965,.828,"Dashed line marks the nominal cut",.022,muted(),32);
  double maxp = 0.;
  for (const auto &id : ids)
    for (const auto &sample : {"raw","weighted"})
      for (const auto &[lo,r] : table.at({sample,id,b,"threshold"}))
        if (r.a>0.)
        {
          const double p = std::min(1.,r.m()/r.a), n = r.a*r.a/r.a2;
          maxp = std::max(maxp,100.*(n*p+.5+std::sqrt(n*p*(1.-p)+.25))/(n+1.));
        }
  const double top = std::min(102.,std::max(5.,std::ceil(maxp*1.08/5.)*5.));
  for (int h = 0; h < 3; ++h)
  {
    page.cd();
    text(middle(h), .745, decay(h), .036, ink(), 22, true);
    panel(page,h,.16,.705,-1.5,31.5,top,"Pair efficiency (%)",true,"Threshold (clusters)");
    TLine line(15.,0.,15.,top);
    line.SetLineStyle(2);
    line.SetLineColor(muted());
    line.SetLineWidth(2);
    line.DrawClone();
    for (int j : {1,0})
    {
      const string sample = j ? "weighted" : "raw";
      const auto &values = table.at({sample,ids[h],b,"threshold"});
      const auto &baseline = total(table,sample,h,b);
      double last = baseline.a;
      for (const auto &[lo,r] : values)
      {
        const auto same = [](double a,double d) { return std::abs(a-d) <= 1.e-7*std::max(1.,d); };
        if (!same(r.a,baseline.a) || (r.m() > last && !same(last,r.m())) || (lo==15. && !same(r.m(),baseline.m())))
          throw std::runtime_error("Non-nested weight scan or inconsistent nominal bin");
        last = r.m();
      }
      efficiency(values,j ? red() : blue(),j ? 25 : 20,true);
    }
    page.cd();
    const auto &r = total(table,"raw",h,b);
    text(middle(h),.135,"At 15     " + fixed(r.m(),0) + " / " + fixed(r.a,0) + " raw pairs",.023,ink(),22,true);
  }
  text(.035,.075,"Each track must exceed the chosen threshold. The two tracks must have distinct IDs. The accepted truth sample stays fixed.",.022,muted());
  text(.035,.032,"Vertical bars show approximate 68% Wilson intervals using effective counts for weighted points. Adjacent thresholds share decays.",.021,muted());
  save(page,out/("threshold_" + suffix));
}
// The joint profile uses the second daughter (the charged pion in both
// baryon channels). Each cell has its own accepted-truth denominator.
void joint_plot(const Table &data, const Table &profiles, const fs::path &out,
                const string &scope, int b, const string &suffix)
{
  const double radius[]{0,2,4,6,10,20,1e9};
  const double pt[]{0,.1,.15,.2,.25,.3,.4,.6,1e9};
  const char *const fill[]{"#EEF4F7","#D2E6EF","#A9CFE0","#71B1C6","#3983A3","#205883","#12395C"};
  const double cuts[]{1, 5, 10, 20, 40, 60};
  TCanvas page("tracking_joint", "", 1920, 1060);
  begin(page, "Pair efficiency by pion momentum and decay radius", scope);
  text(.035,.839,"M/A (%)",.022,ink(),12,true);
  const string key_labels[]{"0-1","1-5","5-10","10-20","20-40","40-60","60-100"};
  for (int c=0; c<7; ++c)
  {
    const double x = .12 + .104*c;
    box(x,.826,x+.017,.853,color(fill[c]));
    text(x+.023,.839,key_labels[c],.020,ink());
  }
  text(.965,.839,"Blank = no entries",.020,muted(),32);
  for (int h=0;h<3;++h)
  {
    const double x0 = left(h)+.045, dx = .033, dy = .040;
    for (int w=0; w<2; ++w)
    {
      const string sample = w ? "weighted" : "raw";
      const double y0 = w ? .176 : .496;
      text(x0+4*dx,y0+.277,labels[h]+"   #upoint   "+daughters[h][1]+(w?"    weighted":"    raw"),.027,ink(),22,true);
      double A = 0., M = 0.;
      for (int ir=0; ir<6; ++ir)
      {
        string ylab = edge(radius[ir]) + (ir==5 ? "+" : "-"+edge(radius[ir+1]));
        text(x0-.005,y0+(ir+.5)*dy,ylab,.018,ink(),32);
        const auto &series = data.at({sample,ids[h],b,std::to_string(radius[ir])});
        for (int ip=0; ip<8; ++ip)
        {
          const auto &r=series.at(pt[ip]);
          if (r.hi != pt[ip+1]) throw std::runtime_error("Unexpected joint pT bin");
          A += r.a; M += r.m();
          if (!r.a) continue;
          const double eff = 100.*r.m()/r.a;
          const int key = std::upper_bound(cuts,cuts+6,eff)-cuts;
          const double x=x0+ip*dx,y=y0+ir*dy;
          box(x+.0005,y+.001,x+dx-.0005,y+dy-.001,color(fill[key]));
          const string val = eff>0 && eff<.05 ? "<0.1" : fixed(eff,eff>=99.95 ? 0 : 1);
          text(x+.5*dx,y+.5*dy,val,.019,key>=4?kWhite:ink(),22);
          if (r.a*r.a/r.a2 < 10.) box(x+dx-.004,y+dy-.009,x+dx-.0005,y+dy-.001,color("#F38D18"));
        }
      }
      const auto &ref=total(profiles,sample,h,b);
      if (std::abs(A-ref.a)>1.e-7*std::max(1.,ref.a) || std::abs(M-ref.m())>1.e-7*std::max(1.,ref.m()))
        throw std::runtime_error("Joint and one-dimensional counts disagree");
    }
    for (int ip=0;ip<8;++ip)
      text(x0+(ip+.5)*dx,.151,edge(pt[ip])+(ip==7?"+":""),.02,ink(),22);
  }
  text(.5,.093,"Horizontal   Truth pion p_{T} lower bin edge (GeV/#it{c})       #upoint       Vertical   Truth decay radius (cm)",.023,ink(),22);
  box(.036,.023,.045,.041,color("#F38D18"));
  text(.053,.032,"Orange corner marks fewer than 10 effective accepted decays. This flag does not remove any cell.",.022,muted());
  save(page,out/("pt_radius_"+suffix));
}
} // namespace lfjet_tracking_plots

void plot_tracking_diagnostics(const char *output_dir, const char *region = "JC",
                               const char *jet = "pt5_inf", int bin = 0)
{
  using namespace lfjet_tracking_plots;
  if (bin < -1 || bin > 7) throw std::runtime_error("Choose a V0 bin from 0 to 7 or -1 for all bins");
  const string area(region), group = area=="Inclusive" ? "all" : jet;
  const std::map<string,string> jet_text{{"all","no jet requirement"}, {"pt5_inf","truth jet p_{T} > 5 GeV/#it{c}"},
    {"pt10_inf","truth jet p_{T} > 10 GeV/#it{c}"}, {"pt5_10","truth jet p_{T} from 5 to 10 GeV/#it{c}"}};
  const std::map<string,string> cone{{"JC","Jet cone"}, {"PC+","PC+"}, {"PC-","PC-"}, {"PC","Pooled PCs"}, {"Inclusive","Inclusive"}};
  const string scope = cone.at(area) + "   #upoint   " + jet_text.at(group);
  const string focus = scope + "   #upoint   truth V^{0} p_{T} = " + interval(bin) + " GeV/#it{c}";
  const string suffix = bin<0 ? "integrated" : "bin"+std::to_string(bin);
  const fs::path src(output_dir);
  const auto out = src/"plots"/(area+"_"+group);
  const auto table = read(src/"diagnostics.csv",area,group,bin);
  fs::create_directories(out);
  for (const auto &mode : {"raw","weighted"}) plot_stack(table,out,scope,mode);
  counts(table,out,focus,bin,suffix);
  scan(table,out,focus,bin,suffix);
  for (const auto &axis : {"first_pt","second_pt","radius","first_weight","second_weight"})
    profile(table,out,focus,bin,axis,suffix);
  if (fs::is_regular_file(src/"pt_radius.csv"))
    joint_plot(read(src/"pt_radius.csv",area,group,bin,true),table,out,focus,bin,suffix);
}
