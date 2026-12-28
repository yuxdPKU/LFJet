#include "../../style/MC29Style.h"
// Build: c++ -O2 -I ANALYSIS_INCLUDE compare_migration.cc $(root-config --cflags --libs)
// Run: compare_migration TABLES_DIR OUT_DIR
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
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
namespace fs=std::filesystem;
using lfmc::Row;
const std::array<std::string,4> species{"Kshort","Lambda","LambdaBar","LambdaPlusLambdaBar"};
const std::vector<std::string> cones{"JC","PC+","PC-","Out"};
constexpr auto &v0_edges=lambda_ks_jet::v0_pt_edges;
constexpr int nv=v0_edges.size()-1;
constexpr std::array<int,9> jet_edges{5,10,15,20,25,30,40,60,100};
constexpr int nj=jet_edges.size();
constexpr std::array<int,2> cuts{5,10};

void require(bool ok,const std::string &why)
{
  if (!ok) throw std::runtime_error(why);
}

struct W
{
  long long raw=0;
  double w=0,w2=0;
  void add(const W &x) {raw+=x.raw; w+=x.w; w2+=x.w2;}
  double use(bool weighted) const {return weighted?w:raw;}
};

W parse(const Row &r)
{
  const auto &text=r.at("raw");
  std::size_t read;
  const W w{std::stoll(text,&read),lfmc::as_double(r.at("sumw")),lfmc::as_double(r.at("sumw2"))};
  require(read==text.size()&&w.raw>0&&std::isfinite(w.w)&&std::isfinite(w.w2)&&w.w>0&&w.w2>0,
          "Invalid raw/weighted response counts");
  return w;
}

std::string limits(double a,double b)
{
  std::ostringstream label; label<<a<<'-'<<b; return label.str();
}

enum Kind { V0, Jet, Cone };

struct Matrix
{
  Kind kind;
  std::string species_name;
  int threshold;
  bool conditional;
  std::vector<std::string> x,y;
  std::vector<W> cells;

  Matrix(Kind kind,std::string name,int threshold,bool conditional)
      : kind(kind),species_name(std::move(name)),threshold(threshold),conditional(conditional)
  {
    if (kind==V0)
    {
      for (int b=0;b<nv;++b) x.push_back(limits(v0_edges[b],v0_edges[b+1]));
      y=x;
      y.push_back("Out p_{T}");
      if (!conditional)
      {
        x.push_back("Feed-in");
        y.insert(y.end(),{"Out cone","Jet fail","Lost V^{0}"});
      }
    }
    else if (kind==Jet)
    {
      for (int i=0;i<nj;++i) y.push_back(i+1<nj?limits(jet_edges[i],jet_edges[i+1]):">100");
      x.assign(y.begin()+(threshold==10),y.end());
      if (!conditional)
      {
        x.insert(x.end(),{"Below cut","Jet rejected","No jet"});
        y=x;
      }
    }
    else
    {
      x=y=cones;
      if (!conditional)
      {
        x.insert(x.end(),{"Below","Veto","No jet","Out z","Out #eta"});
        y.insert(y.end(),{"Below","Veto","No jet","Lost V^{0}"});
      }
    }
    cells.resize(x.size()*y.size());
  }

  const char *observable() const {return kind==V0?"v0":kind==Jet?"jet":"cone";}
  const char *name_mode() const {return conditional?"conditional":"response";}
  const char *basis() const {return kind==Jet&&conditional?"axis_matched_event":"primary_V0";}
  std::string stem() const
  {
    return std::string(observable())+(kind==V0?"_"+species_name:"")+"_pt"+std::to_string(threshold)+"_"+name_mode();
  }
  void add(int i,int j,const W &w)
  {
    require(i>=0&&i<static_cast<int>(x.size())&&j>=0&&j<static_cast<int>(y.size()),
            "Invalid matrix index: "+stem());
    cells[static_cast<std::size_t>(i)*y.size()+j].add(w);
  }
  const W &get(int i,int j) const{return cells[static_cast<std::size_t>(i)*y.size()+j];}
};

struct Pair
{
  Matrix response,conditional;
  Pair(Kind kind,const std::string &name,int cut):response(kind,name,cut,false),conditional(kind,name,cut,true){}
};

struct Matrices
{
  std::vector<Pair> v0;
  std::array<Pair,2> jet{Pair(Jet,"all",5),Pair(Jet,"all",10)};
  std::array<Pair,2> cone{Pair(Cone,"all",5),Pair(Cone,"all",10)};

  Matrices(){for (auto cut:cuts) for (const auto &s:species) v0.emplace_back(V0,s,cut);}
};

struct Side
{
  std::string region,state;
  int jet,particle;
  bool has_ref() const {return state=="selected";}
  bool in_cone() const {return region=="JC"||region=="PC+"||region=="PC-";}
  // joint_response uses [0,5] index 0 and (5,10] index 1.
  bool passes(int cut) const {return has_ref()&&jet>=(cut==5?1:2);}
};

Side side(const Row &row,const std::string &prefix)
{
  Side s{row.at(prefix+"_region"),row.at(prefix+"_jet_state"),lfmc::as_int(row.at(prefix+"_jet_bin")),
          lfmc::as_int(row.at(prefix+"_v0_bin"))};
  require(s.particle>=-1&&s.particle<nv&&s.jet>=-1&&s.jet<=nj&&
          (s.state=="selected"||s.state=="underthreshold"||s.state=="dropped_eta"||
           s.state=="dropped_overlap"||s.state=="lost_jet")&&
          (s.state!="selected"||s.jet>0),"Invalid joint response coordinates");
  return s;
}

int cone(const Side &s)
{
  if (s.region=="outcone") return 3;
  const auto found=std::find(cones.begin(),cones.begin()+3,s.region);
  require(found!=cones.begin()+3,"Selected reference does not have a cone category");
  return found-cones.begin();
}

int cone_extended(const Side &s,int cut)
{
  if (s.region=="outside_z") return 7;
  if (s.region=="outside_eta") return 8;
  if (s.passes(cut)) return cone(s);
  if (s.state=="underthreshold"||s.state=="selected") return 4;
  if (s.state=="dropped_eta"||s.state=="dropped_overlap") return 5;
  return 6;
}

int joint_jet(const Side &s,int cut)
{
  const int first=cut==5?1:2;
  const int n_physical=nj+1-first;
  if (s.passes(cut)) return s.jet-first;
  if (s.state=="underthreshold"||s.state=="selected") return n_physical;
  if (s.state=="dropped_eta"||s.state=="dropped_overlap") return n_physical+1;
  return n_physical+2;
}

void v0_cone_inputs(const fs::path &file,Matrices &matrices)
{
  for (const auto &r:lfmc::read_csv(file.string(),{"sample","fold","species","truth_region","truth_jet_state",
      "truth_jet_bin","truth_v0_bin","reco_region","reco_jet_state","reco_jet_bin","reco_v0_bin","raw","sumw","sumw2"}))
  {
    if (r.at("sample")!="nominal"||r.at("fold")!="all") continue;
    const auto result=std::find(species.begin(),species.begin()+3,r.at("species"));
    require(result!=species.begin()+3,"Unexpected species in Run 29 V0 response");
    const int which=result-species.begin();
    const auto t=side(r,"truth"), q=side(r,"reco");
    const bool lost=q.region=="lost_candidate";
    require(!lost||q.particle<0,"Lost V0 row contained a reco pT bin");
    const auto value=parse(r);
    for (int sc=0;sc<2;++sc)
    {
      const int cut=cuts[sc];
      const bool truth=t.passes(cut), reco=q.passes(cut);
      const bool t_v0=truth&&t.in_cone()&&t.particle>=0;
      const bool r_v0=reco&&!lost&&q.in_cone()&&q.particle>=0;
      auto add_species=[&](int group) {
        auto &pair=matrices.v0.at(sc*species.size()+group);
        if (t_v0||r_v0)
        {
          int y=q.particle;
          if (lost) y=nv+3;
          else if (!reco) y=nv+2;
          else if (!q.in_cone()) y=nv+1;
          else if (q.particle<0) y=nv;
          pair.response.add(t_v0?t.particle:nv,y,value);
        }
        // Keep the same truth eligibility as the matched truth part of the full
        // matrix. Reco pT remains usable without a selected reco reference.
        if (t_v0&&!lost) pair.conditional.add(t.particle,q.particle>=0?q.particle:nv,value);
      };
      add_species(which);
      if (which>0) add_species(3);
      if ((truth||reco)&&(t.particle>=0||q.particle>=0))
      {
        matrices.jet[sc].response.add(joint_jet(t,cut),joint_jet(q,cut),value);
        matrices.cone[sc].response.add(cone_extended(t,cut),lost?7:cone_extended(q,cut),value);
      }
      if (truth&&q.has_ref()&&!lost&&t.particle>=0&&q.particle>=0)
        matrices.cone[sc].conditional.add(cone(t),cone(q),value);
    }
  }
}

struct JetSide
{
  std::string state;
  int bin;
  bool ref() const {return state=="selected";}
};

JetSide jet_side(const Row &r,const std::string &s)
{
  JetSide result{r.at(s+"_state"),lfmc::as_int(r.at(s+"_jet_bin"))};
  require((result.ref()&&result.bin>=0&&result.bin<nj)||
          (!result.ref()&&result.bin==-1&&(result.state=="no_selected_reference"||result.state=="no_reco_event")),
          "Invalid >5 baseline jet response row");
  if (result.ref())
  {
    const double lo=lfmc::as_double(r.at(s+"_jet_low")),hi=lfmc::as_double(r.at(s+"_jet_high"));
    require(lo==jet_edges[result.bin]&&(result.bin+1<nj?hi==jet_edges[result.bin+1]:std::isinf(hi)&&hi>0),
            "Unexpected reference jet pT edges");
  }
  return result;
}

void jet_inputs(const fs::path &file,Matrices &matrices)
{
  for (const auto &r:lfmc::read_csv(file.string(),{"sample","fold","jet","truth_state","truth_jet_bin",
      "truth_jet_low","truth_jet_high","reco_state","reco_jet_bin","reco_jet_low","reco_jet_high","association","raw","sumw","sumw2"}))
  {
    if (r.at("sample")!="nominal"||r.at("fold")!="all"||r.at("jet")!="pt5_inf") continue;
    if (r.at("association")!="axis_matched") continue;
    const auto t=jet_side(r,"truth"),q=jet_side(r,"reco");
    require(t.ref()&&q.ref(),"Missing jet reference in matched event");
    const auto value=parse(r);
    for (int sc=0;sc<2;++sc)
    {
      // Pair matching uses the >5 base. 5–10 can be retained on reco y for a
      // truth >10 crossing rather than discarded by the threshold projection.
      if (t.bin>=sc) matrices.jet[sc].conditional.add(t.bin-sc,q.bin,value);
    }
  }
}

std::string cell_label(double p)
{
  std::ostringstream text;
  if (p>0&&p<.001) return "<0.1";
  text<<std::fixed<<std::setprecision(p>=.9995?0:1)<<100*p;
  return text.str();
}

void title(double x,double y,const char *s,double size,bool sideways=false)
{
  TLatex label;
  label.SetNDC(); label.SetTextFont(42);label.SetTextSize(size);
  if (sideways) label.SetTextAngle(90);
  label.DrawLatex(x,y,s);
}

void draw(const Matrix &m,bool weighted,const fs::path &out,std::vector<Row> &cells,std::vector<Row> &summary)
{
  const std::string mode=weighted?"weighted":"raw";
  const auto file=out/mode/(m.stem()+".png");
  TCanvas canvas(m.stem().c_str(),"",1170,1060);
  canvas.SetMargin(.205,.18,.204,.245);
  const int nx=m.x.size(),ny=m.y.size();
  TH2D hist(("h_"+m.stem()).c_str(),"",nx,0,nx,ny,0,ny);
  hist.SetDirectory(nullptr);hist.SetStats(false);hist.SetMinimum(0);hist.SetMaximum(100.);
  for (int i=0;i<nx;++i) hist.GetXaxis()->SetBinLabel(i+1,m.x[i].c_str());
  for (int j=0;j<ny;++j) hist.GetYaxis()->SetBinLabel(j+1,m.y[j].c_str());
  hist.GetXaxis()->LabelsOption(nx>7?"v":"h");
  hist.GetXaxis()->SetLabelSize(nx>7?.031:.038);
  hist.GetYaxis()->SetLabelSize(.032);
  hist.GetZaxis()->SetLabelSize(.027);
  // Suppress numerical axes; the bin labels and percentages are the display.
  hist.GetXaxis()->SetTickLength(0);
  hist.GetYaxis()->SetTickLength(0);
  double total=0,diagonal=0;
  long long raw=0; int supported=0;
  std::vector<std::vector<double>> fractions(nx,std::vector<double>(ny));
  for (int i=0;i<nx;++i)
  {
    W column;
    for (int j=0;j<ny;++j) column.add(m.get(i,j));
    const double denom=column.use(weighted);
    double check=0;
    raw+=column.raw; total+=denom;
    supported+=denom>0;
    for (int j=0;j<ny;++j)
    {
      const auto &w=m.get(i,j);
      if (m.x[i]==m.y[j]) diagonal+=w.use(weighted);
      const double p=denom>0?w.use(weighted)/denom:0;
      fractions[i][j]=p;check+=p;
      hist.SetBinContent(i+1,j+1,100*p);
      cells.push_back({{"measure",mode},{"observable",m.observable()},{"species",m.species_name},
        {"threshold",std::to_string(m.threshold)},{"population",m.name_mode()},{"basis",m.basis()},
        {"truth_bin",m.x[i]},{"reco_bin",m.y[j]},{"raw",std::to_string(w.raw)},
        {"sumw",lfmc::number(w.w)},{"sumw2",lfmc::number(w.w2)},{"truth_raw",std::to_string(column.raw)},
        {"truth_sumw",lfmc::number(column.w)},{"truth_neff",column.w2>0?lfmc::number(column.w*column.w/column.w2):""},
        {"column_fraction",denom>0?lfmc::number(p):""}});
    }
    require(denom<=0||std::abs(check-1)<1e-12,"Truth column failed normalization");
  }
  summary.push_back({{"measure",mode},{"observable",m.observable()},{"species",m.species_name},
      {"threshold",std::to_string(m.threshold)},{"population",m.name_mode()},{"basis",m.basis()},{"raw",std::to_string(raw)},
      {"total",lfmc::number(total)},{"supported_columns",std::to_string(supported)},
      {"diagonal_fraction",total>0?lfmc::number(diagonal/total):""}});
  hist.Draw("COLZ");
  canvas.Update();
  TLatex cell;
  cell.SetTextAlign(22);cell.SetTextFont(42);cell.SetTextSize(nx>7?.020:.031);
  for (int i=0;i<nx;++i)
    for (int j=0;j<ny;++j)
      if (fractions[i][j]>0)
      {
        cell.SetTextColor(fractions[i][j]<.35?kWhite:kBlack);
        cell.DrawLatex(i+.5,j+.5,cell_label(fractions[i][j]).c_str());
      }
  title(.33,.026,m.kind==V0?"Truth V^{0} p_{T} [GeV]":m.kind==Jet?"Truth jet p_{T} [GeV]":"Truth cone",.035);
  title(.033,.35,m.kind==V0?"Reco V^{0} p_{T} [GeV]":m.kind==Jet?"Reco jet p_{T} [GeV]":"Reco cone",.034,true);
  lfmcplot::mark(.042,.951,.034);
  lfmcplot::label(.956,.951,weighted?"Run 29, weighted":"Run 29, unweighted",.031,32);
  lfmcplot::label(.956,.901,"R = 0.4, p_{T}^{jet} > "+std::to_string(m.threshold)+" GeV",.029,32);
  const std::string particle = m.kind!=V0 ? "" : m.species_name=="Kshort"?"K^{0}_{S}   ":
    m.species_name=="LambdaBar"?"#bar{#Lambda}   ":m.species_name=="Lambda"?"#Lambda   ":"#Lambda + #bar{#Lambda}   ";
  lfmcplot::label(.063,.827,particle+(m.conditional?"Conditional migration":"Response matrix")+
    (m.kind==Jet && m.conditional?", axis-matched jets":", primary V^{0}"),.029);
  lfmcplot::label(.063,.785,"Percentage per truth column",.026);
  hist.GetZaxis()->SetTitle("Fraction [%]");
  hist.GetZaxis()->SetTitleOffset(1.30);hist.GetZaxis()->SetTitleSize(.033);
  lfmcplot::finish(canvas);
  canvas.SaveAs(file.c_str());
  require(fs::is_regular_file(file)&&fs::file_size(file)>0,"Missing output "+file.string());
}
} // namespace

int main(int argc,char **argv)
try
{
  if (argc!=3) {std::cerr<<"Usage: compare_migration TABLES_DIR OUT_DIR\n";return 2;}
  const fs::path tables(argv[1]),out(argv[2]);
  require(!fs::exists(out),"Choose a fresh output directory for this comparison");
  Matrices matrices;
  v0_cone_inputs(tables/"joint_response.csv",matrices);
  jet_inputs(tables/"edge_jet_response.csv",matrices);
  lfmcplot::init();
  gStyle->SetOptStat(0);gStyle->SetPalette(kBird);
  fs::create_directories(out/"raw");
  fs::create_directories(out/"weighted");
  std::vector<Row> cells,summary;
  for (bool weighted:{false,true})
  {
    const auto render=[&](const Pair &p)
    {
      draw(p.response,weighted,out,cells,summary);
      draw(p.conditional,weighted,out,cells,summary);
    };
    for (const auto &p:matrices.v0) render(p);
    for (const auto &p:matrices.jet) render(p);
    for (const auto &p:matrices.cone) render(p);
  }
  lfmc::write_csv((out/"cells.csv").string(),
      {"measure","observable","species","threshold","population","basis","truth_bin","reco_bin","raw","sumw","sumw2",
       "truth_raw","truth_sumw","truth_neff","column_fraction"},cells);
  lfmc::write_csv((out/"summary.csv").string(),
      {"measure","observable","species","threshold","population","basis","raw","total","supported_columns","diagonal_fraction"},summary);
  std::cout<<"Wrote "<<summary.size()<<" matrices to "<<out<<'\n';
}
catch(const std::exception &error)
{
  std::cerr<<"Migration comparison failed: "<<error.what()<<'\n';return 1;
}
