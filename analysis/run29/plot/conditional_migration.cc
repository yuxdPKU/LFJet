#include "../../style/MC29Style.h"
// Compile with c++ -O2 -I ANALYSIS_INCLUDE conditional_migration.cc $(root-config --cflags --libs)
// Usage: conditional_migration TABLES_DIR OUTPUT_DIR
#include "lfjet_csv.h"
#include "v0_candidate_categories.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
namespace fs = std::filesystem;
using lfmc::Row;
constexpr const auto &v0_edges = lambda_ks_jet::v0_pt_edges;
constexpr int n_v0 = static_cast<int>(v0_edges.size()) - 1;
constexpr std::array<double, 9> jet_edges{5,10,15,20,25,30,40,60,100};
constexpr std::array<double, 10> joint_jet_edges{0,5,10,15,20,25,30,40,60,100};
const std::vector<std::string> cones{"JC","PC+","PC-","Out"};

void require(bool ok,const std::string &message)
{
  if (!ok) throw std::runtime_error(message);
}

std::string interval(double low, double high)
{
  std::ostringstream title;
  title << low << "-" << high;
  return title.str();
}

struct Weight
{
  long long raw = 0;
  double sum = 0, variance = 0;

  void add(const Weight &other)
  {
    raw += other.raw;
    sum += other.sum;
    variance += other.variance;
  }
};

Weight read_weight(const Row &row)
{
  const auto &raw_text = row.at("raw");
  std::size_t end;
  const long long raw = std::stoll(raw_text, &end);
  const double sum=lfmc::as_double(row.at("sumw")), variance=lfmc::as_double(row.at("sumw2"));
  require(end==raw_text.size()&&raw>0&&std::isfinite(sum)&&sum>0&&std::isfinite(variance)&&variance>0,
          "Invalid weighted migration row");
  return {raw,sum,variance};
}

bool close(double a, double b)
{
  return std::abs(a-b) <= 1e-12 * std::max({std::abs(a),std::abs(b),1.0});
}

struct Matrix
{
  std::string observable, scope, file, title, subtitle, x_title, y_title, basis;
  std::vector<std::string> x,y;
  std::vector<Weight> entries;

  void prepare() {entries.resize(x.size()*y.size());}
  void add(int xi,int yi,const Weight &w)
  {
    require(xi>=0&&static_cast<std::size_t>(xi)<x.size()&&yi>=0&&static_cast<std::size_t>(yi)<y.size(),
            "Migration index outside output matrix");
    entries[static_cast<std::size_t>(xi)*y.size()+yi].add(w);
  }

  const Weight &cell(std::size_t i,std::size_t j) const {return entries[i*y.size()+j];}
};

Matrix v0_matrix(int threshold)
{
  const auto scope = threshold ? "pt"+std::to_string(threshold)+"_inf" : "v0only";
  Matrix m{"v0_pt",scope,"conditional_v0_pt_"+scope,
           "V^{0} p_{T} migration",
           threshold ? "Truth reference jet p_{T} > "+std::to_string(threshold)+" GeV" : "Inclusive in reference jets and cone assignment",
           "Truth V^{0} p_{T} [GeV]","Reco V^{0} p_{T} [GeV]","V0_candidate",{}, {}, {}};
  for (int i=0;i<n_v0;++i) m.x.push_back(interval(v0_edges[i],v0_edges[i+1]));
  m.y=m.x;
  m.y.push_back("Out p_{T}");
  m.prepare();
  return m;
}

Matrix cone_matrix(int threshold)
{
  const auto scope="pt"+std::to_string(threshold)+"_inf";
  Matrix m{"cone",scope,"conditional_cone_"+scope,
           "V^{0} cone assignment", "Recorded truth/reco axes  |  Truth jet p_{T} > "+std::to_string(threshold)+" GeV",
           "Truth cone","Reco cone","V0_candidate",cones,cones,{}};
  m.prepare();
  return m;
}

Matrix jet_matrix(int threshold)
{
  const auto scope="pt"+std::to_string(threshold)+"_inf";
  Matrix m{"jet_pt",scope,"conditional_jet_pt_"+scope,
           "Reference jet p_{T} migration","Axis-matched #DeltaR < 0.2  |  Truth jet p_{T} > "+std::to_string(threshold)+" GeV",
           "Truth jet p_{T} [GeV]","Reco jet p_{T} [GeV]","event",{}, {}, {}};
  for (std::size_t i=0;i<jet_edges.size();++i)
  {
    const auto label=i+1<jet_edges.size()?interval(jet_edges[i],jet_edges[i+1]):">100";
    if (jet_edges[i]>=threshold) m.x.push_back(label);
    m.y.push_back(label);
  }
  m.prepare();
  return m;
}

int region(const std::string &s)
{
  if (s=="outcone") return 3;
  const auto found=std::find(cones.begin(),cones.begin()+3,s);
  require(found!=cones.begin()+3,"Expected a cone or outcone for a recorded reference");
  return static_cast<int>(found-cones.begin());
}

void verify_selected_jet(const Row &row,const std::string &side,int bin)
{
  if (row.at(side+"_jet_state")!="selected") return;
  const double lo=lfmc::as_double(row.at(side+"_jet_low"));
  const double hi=lfmc::as_double(row.at(side+"_jet_high"));
  require(bin>0 && bin < static_cast<int>(joint_jet_edges.size()) &&
              lo==joint_jet_edges.at(bin) &&
              (bin+1==static_cast<int>(joint_jet_edges.size()) ? std::isinf(hi)&&hi>0 : hi==joint_jet_edges.at(bin+1)),
          "Invalid selected reference jet bin in joint_response.csv");
}

void candidate_matrices(const fs::path &file,Matrix &all,std::array<Matrix,2> &v0,std::array<Matrix,2> &cone)
{
  const auto rows=lfmc::read_csv(file.string(),{"sample","fold","species","truth_region","truth_jet_state",
      "truth_jet_bin","truth_jet_low","truth_jet_high","truth_v0_bin","reco_region","reco_jet_state",
      "reco_jet_bin","reco_jet_low","reco_jet_high","reco_v0_bin","raw","sumw","sumw2"});
  for (const auto &row:rows)
  {
    if (row.at("sample")!="nominal" || row.at("fold")!="all" || row.at("reco_region")=="lost_candidate") continue;
    const auto &name=row.at("species");
    require(name=="Kshort"||name=="Lambda"||name=="LambdaBar","Unexpected species in joint_response.csv");
    const int x=lfmc::as_int(row.at("truth_v0_bin")), y=lfmc::as_int(row.at("reco_v0_bin"));
    require(x>=-1&&x<n_v0&&y>=-1&&y<n_v0,"Invalid V0 pT bin");
    if (x<0) continue;
    const Weight w=read_weight(row);
    all.add(x,y<0?n_v0:y,w);

    const int tj=lfmc::as_int(row.at("truth_jet_bin")),rj=lfmc::as_int(row.at("reco_jet_bin"));
    verify_selected_jet(row,"truth",tj);
    verify_selected_jet(row,"reco",rj);
    if (row.at("truth_jet_state")!="selected") continue;
    const bool reco=row.at("reco_jet_state")=="selected";
    for (int i=0;i<2;++i)
    {
      if (joint_jet_edges[tj] < (i==0?5:10)) continue;
      v0[i].add(x,y<0?n_v0:y,w);
      if (reco&&y>=0) cone[i].add(region(row.at("truth_region")),region(row.at("reco_region")),w);
    }
  }
}

void event_matrices(const fs::path &file,std::array<Matrix,2> &jets)
{
  for (const auto &row:lfmc::read_csv(file.string(),{"sample","fold","jet","truth_state","truth_jet_bin","truth_jet_low",
      "truth_jet_high","reco_state","reco_jet_bin","reco_jet_low","reco_jet_high","association","raw","sumw","sumw2"}))
  {
    // Use the >5 baseline for actual axis pairs. Reapplying >10 to truth
    // preserves crossings into recorded 5-10 GeV reco reference jets.
    if (row.at("sample")!="nominal"||row.at("fold")!="all"||row.at("jet")!="pt5_inf"||
        row.at("association")!="axis_matched") continue;
    require(row.at("truth_state")=="selected"&&row.at("reco_state")=="selected","Invalid matched-axis entry");
    const auto bin=[&](const std::string &side){
      const int id=lfmc::as_int(row.at(side+"_jet_bin"));
      const double lo=lfmc::as_double(row.at(side+"_jet_low")),hi=lfmc::as_double(row.at(side+"_jet_high"));
      require(id>=0&&id<static_cast<int>(jet_edges.size())&&lo==jet_edges[id]&&
                  (id+1==static_cast<int>(jet_edges.size()) ? std::isinf(hi)&&hi>0 : hi==jet_edges[id+1]),
              "Invalid matched-axis jet bin in edge_jet_response.csv");
      return id;
    };
    const int x=bin("truth"),y=bin("reco");
    const auto w=read_weight(row);
    jets[0].add(x,y,w);
    if (x>0) jets[1].add(x-1,y,w);
  }
}

void text(double x,double y,const std::string &value,double size)
{
  TLatex latex;
  latex.SetNDC();
  latex.SetTextFont(42);
  latex.SetTextSize(size);
  latex.DrawLatex(x,y,value.c_str());
}

std::string pct(double value)
{
  std::ostringstream label;
  if (value>0&&value<.0001) return "<.01";
  label<<std::fixed<<std::setprecision(value<.01?2:1)<<100*value;
  return label.str();
}

void draw(const Matrix &m,const fs::path &out,std::vector<Row> &cells,std::vector<Row> &summaries)
{
  const int nx=m.x.size(),ny=m.y.size();
  TCanvas canvas(m.file.c_str(),"",1180,1070);
  canvas.SetMargin(.205,.18,.204,.247);
  canvas.SetTicks(1,1);
  TH2D matrix(("hist_"+m.file).c_str(),"",nx,0,nx,ny,0,ny);
  matrix.SetDirectory(nullptr);
  matrix.SetStats(false);
  matrix.SetMinimum(0);
  matrix.SetMaximum(100.);
  for (int i=0;i<nx;++i) matrix.GetXaxis()->SetBinLabel(i+1,m.x[i].c_str());
  for (int j=0;j<ny;++j) matrix.GetYaxis()->SetBinLabel(j+1,m.y[j].c_str());
  matrix.GetXaxis()->LabelsOption(nx>4?"v":"h");
  matrix.GetXaxis()->SetLabelSize(nx>4?.035:.041);
  matrix.GetYaxis()->SetLabelSize(.035);
  matrix.GetZaxis()->SetLabelSize(.031);

  Weight all, diagonal, crossing;
  int occupied=0;
  std::vector<std::vector<double>> fractions(nx,std::vector<double>(ny));
  for (int i=0;i<nx;++i)
  {
    Weight column;
    for (int j=0;j<ny;++j) column.add(m.cell(i,j));
    all.add(column);
    if (column.sum>0) ++occupied;
    double normalization=0;
    for (int j=0;j<ny;++j)
    {
      const auto &w=m.cell(i,j);
      if (m.x[i]==m.y[j]) diagonal.add(w);
      if (m.observable=="jet_pt"&&m.scope=="pt10_inf"&&j==0) crossing.add(w);
      const double fraction=column.sum>0?w.sum/column.sum:0;
      normalization+=fraction;
      fractions[i][j]=fraction;
      matrix.SetBinContent(i+1,j+1,100*fraction);
      cells.push_back({{"observable",m.observable},{"selection",m.scope},{"basis",m.basis},
          {"truth",m.x[i]},{"reco",m.y[j]},{"raw",std::to_string(w.raw)},{"sumw",lfmc::number(w.sum)},
          {"sumw2",lfmc::number(w.variance)},{"truth_raw",std::to_string(column.raw)},
          {"truth_sumw",lfmc::number(column.sum)},{"truth_neff",column.variance>0?
              lfmc::number(column.sum*column.sum/column.variance):""},
          {"column_fraction",column.sum>0?lfmc::number(fraction):""}});
    }
    require(column.sum<=0||close(normalization,1),"Populated column did not normalize to 1");
  }
  summaries.push_back({{"observable",m.observable},{"selection",m.scope},{"basis",m.basis},
      {"raw",std::to_string(all.raw)},{"sumw",lfmc::number(all.sum)},{"sumw2",lfmc::number(all.variance)},
      {"n_eff",all.variance>0?lfmc::number(all.sum*all.sum/all.variance):""},
      {"supported_truth_columns",std::to_string(occupied)},
      {"diagonal_fraction",all.sum>0?lfmc::number(diagonal.sum/all.sum):""},
      {"reco_below_truth_threshold_fraction",m.observable=="jet_pt"&&m.scope=="pt10_inf"&&all.sum>0?
          lfmc::number(crossing.sum/all.sum):""}});

  matrix.Draw("COLZ");
  canvas.Update();
  TLatex values;
  values.SetTextAlign(22);
  values.SetTextSize(nx>4?.021:.035);
  values.SetTextFont(42);
  for (int i=0;i<nx;++i)
    for (int j=0;j<ny;++j)
      if (fractions[i][j]>0)
      {
        values.SetTextColor(fractions[i][j]<.35?kWhite:kBlack);
        values.DrawLatex(i+.5,j+.5,pct(fractions[i][j]).c_str());
      }
  lfmcplot::mark(.04,.956,.035);
  lfmcplot::label(.956,.956,m.title,.033,32);
  lfmcplot::label(.956,.905,m.subtitle,.025,32);
  text(.075,.834,m.basis=="event"?"Run 29, weighted per axis-matched event":"Run 29, weighted per truth-matched primary V^{0}",.027);
  text(.075,.790,"Conditional migration, percent per truth column",.025);
  lfmcplot::label(.517,.031,m.x_title,.034,22);
  matrix.GetZaxis()->SetTitle("Fraction [%]");
  matrix.GetZaxis()->SetTitleSize(.033); matrix.GetZaxis()->SetTitleOffset(1.25);
  TLatex y;
  y.SetNDC();y.SetTextFont(42);y.SetTextSize(.031);y.SetTextAngle(90);
  y.DrawLatex(.032,.34,m.y_title.c_str());
  if (!occupied) text(.36,.52,"No supported truth columns",.04);
  const auto path=out/(m.file+".png");
  lfmcplot::finish(canvas);
  canvas.SaveAs(path.c_str());
  require(fs::is_regular_file(path)&&fs::file_size(path)>0,"Cannot write "+path.string());
}
} // namespace

int main(int argc,char **argv)
try
{
  if (argc!=3)
  {
    std::cerr<<"Usage: conditional_migration TABLES_DIR OUTPUT_DIR\n";
    return 2;
  }
  const fs::path tables(argv[1]),out(argv[2]);
  require(fs::weakly_canonical(tables)!=fs::weakly_canonical(out),"Use a separate output directory");
  Matrix all=v0_matrix(0);
  std::array<Matrix,2> v0{v0_matrix(5),v0_matrix(10)};
  std::array<Matrix,2> cone{cone_matrix(5),cone_matrix(10)};
  std::array<Matrix,2> jet{jet_matrix(5),jet_matrix(10)};
  candidate_matrices(tables/"joint_response.csv",all,v0,cone);
  event_matrices(tables/"edge_jet_response.csv",jet);
  lfmcplot::init();
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  fs::create_directories(out);
  std::vector<Row> cells,summary;
  draw(all,out,cells,summary);
  for (int i=0;i<2;++i)
  {
    draw(v0[i],out,cells,summary);
    draw(jet[i],out,cells,summary);
    draw(cone[i],out,cells,summary);
  }
  lfmc::write_csv((out/"conditional_migration.csv").string(),
      {"observable","selection","basis","truth","reco","raw","sumw","sumw2","truth_raw",
       "truth_sumw","truth_neff","column_fraction"},cells);
  lfmc::write_csv((out/"conditional_migration_summary.csv").string(),
      {"observable","selection","basis","raw","sumw","sumw2","n_eff","supported_truth_columns",
       "diagonal_fraction","reco_below_truth_threshold_fraction"},summary);
  std::cout<<"Wrote "<<summary.size()<<" conditional matrices and "<<cells.size()<<" cells to "<<out<<'\n';
}
catch(const std::exception &error)
{
  std::cerr<<"Conditional migration failed: "<<error.what()<<'\n';
  return 1;
}
