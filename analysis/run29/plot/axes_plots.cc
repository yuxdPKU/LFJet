#include "../../style/MC29Style.h"
#include "../include/PairEfficiency.h"
// Run 29 efficiency tables and paired pT / signed eta panels for matched truth V0s.
#include "../include/lfjet_csv.h"
#include "../include/v0_candidate_categories.h"
#include <TCanvas.h>
#include <TColor.h>
#include <TGraphAsymmErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <memory>

namespace {
using namespace lfmc;
using std::string;
namespace fs=std::filesystem;
const Fields species{"Kshort","Lambda","LambdaBar"};
const Fields samples{"MB","Jet10GeV","Jet12GeV","Jet20GeV","nominal"};
const Fields metrics{"T","A","Pair","M","S","S0","K","F"};
using Index=std::tuple<string,string,string,string,string,string,int>;
struct Count {long long raw{}; double w{},w2{};};
using Counts=std::map<string,Count>;
using Ledger=std::map<Index,Counts>;
struct Definition {string name,top,bottom;};
const std::vector<Definition> definitions{
  {"acceptance","A","T"},{"tracking","Pair","A"},{"selection","F","Pair"},
  {"efficiency","F","T"}};
struct Point {double v=NAN,minus=0,plus=0;};
Point measure(const Count& n,const Count& d) {
  if(n.raw<0||n.raw>d.raw||n.w<-1.e-9||n.w>d.w+1.e-9*std::max(1.,d.w)) throw std::runtime_error("non-nested stage counts");
  if(!(d.w>0&&d.w2>0))return {};
  const double v=std::clamp(n.w/d.w,0.,1.);
  const double neff=d.w*d.w/d.w2;
  const double center=(neff*v+0.5)/(neff+1.), half=std::sqrt(v*(1.-v)*neff+0.25)/(neff+1.);
  return {v,v-std::max(0.,center-half),std::min(1.,center+half)-v};
}
using Measurements=std::map<Index,std::map<string,Point>>;
const std::vector<double> pt(lambda_ks_jet::v0_pt_edges.begin(),lambda_ks_jet::v0_pt_edges.end());
const std::vector<double> eta{-1.1,-.9,-.7,-.5,-.3,-.1,.1,.3,.5,.7,.9,1.1};
const std::vector<double>& edges(const string& axis){return axis=="pt"?pt:eta;}
void require(bool v,const string& message){if(!v)throw std::runtime_error(message);}

Measurements read_counts(const fs::path& tables){
  Ledger inputs;
  for(const auto& row:read_csv((tables/"axes.csv").string(),split_fields("sample fold axis species region jet bin quantity raw sumw sumw2",' '))){
    Index i{row.at("sample"),row.at("fold"),row.at("axis"),row.at("species"),row.at("region"),row.at("jet"),as_int(row.at("bin"))};
    Count p{std::stoll(row.at("raw")),as_double(row.at("sumw")),as_double(row.at("sumw2"))};
    require(inputs[i].emplace(row.at("quantity"),p).second && p.raw>=0 && p.w>=0 && p.w2>=0,"duplicate or invalid axis row");
  }
  // The pT projection must reproduce the same denominators as the correction analysis.
  std::size_t checked=0;
  for(const auto& r:read_csv((tables/"bins.csv").string(),split_fields("sample fold species region jet bin T A Pair M K F",' '))){
    require((!lfmcplot::contained(r.at("region")) || as_double(r.at("A"))==as_double(r.at("T"))) &&
            as_double(r.at("T"))>=as_double(r.at("A")) &&
            as_double(r.at("M"))==as_double(r.at("Pair")) &&
            as_double(r.at("K"))==as_double(r.at("F")),
            "Rebuild bins.csv without daughter acceptance cuts");
    if(r.at("region")=="PC")continue;
    auto& counts=inputs[{r.at("sample"),r.at("fold"),"pt",r.at("species"),r.at("region"),r.at("jet"),as_int(r.at("bin"))}];
    for(auto k:{"T","A","Pair","M","K","F"})
      require(std::abs(counts[k].w-as_double(r.at(k)))<=1.e-8*std::max(1.,counts[k].w),"pT disagrees with bins.csv");
    ++checked;
  }
  require(checked>0,"missing pT validation");
  std::vector<std::pair<string,string>> groups{{"Inclusive","all"}};
  for(auto jet:{"pt5_10","pt5_inf","pt10_inf"})
    for(auto region:{"JC","PC+","PC-","OutsideJC"})groups.emplace_back(region,jet);
  Measurements points;
  auto out=tables/"efficiency_axes.csv";
  std::ofstream file(out);
  file.exceptions(std::ios::badbit|std::ios::failbit);
  file<<std::setprecision(17)<<"sample,fold,species,region,jet,axis,bin,low,high";
  for(auto& k:metrics)file<<",raw_"<<k<<','<<k<<",sumw2_"<<k;
  for(auto& d:definitions)file<<','<<d.name<<','<<d.name<<"_err_down,"<<d.name<<"_err_up";
  file<<'\n';
  for(const auto& sample:samples)for(const string fold:{"all","train","test"})for(auto& s:species)
    for(const auto& [region,jet]:groups){
      std::map<string,Counts> total;
      for(const string axis:{"pt","eta"}){
        const auto& e=edges(axis);
        for(int b=0;b<int(e.size())-1;b++){
          Index key{sample,fold,axis,s,region,jet,b};
          Counts c=inputs[key];
          file<<sample<<','<<fold<<','<<s<<','<<region<<','<<jet<<','<<axis<<','<<b<<','<<e[b]<<','<<e[b+1];
          for(auto& k:metrics){
            const auto v=c[k];
            file<<','<<v.raw<<','<<v.w<<','<<v.w2;
            total[axis][k].raw+=v.raw;
            total[axis][k].w+=v.w;
            total[axis][k].w2+=v.w2;
          }
          const auto same=[](const Count& x,const Count& y) {
            return x.raw==y.raw && x.w==y.w && x.w2==y.w2;
          };
          const bool contained=axis=="eta" || lfmcplot::contained(region);
          require((!contained || same(c.at("A"),c.at("T"))) &&
                  same(c.at("M"),c.at("Pair")) &&
                  same(c.at("K"),c.at("F")), "Rebuild axes.csv without daughter acceptance cuts");
          for(const auto& d:definitions) {
            const auto& numerator=c.at(d.top);
            const auto& denominator=c.at(d.bottom);
            Point p;
            if(d.name=="acceptance" && contained) {
              if(denominator.w>0.) p={1.,0.,0.};
            } else if(d.name=="tracking") {
              if(denominator.w>0.) {
                double e=lfmcplot::pair_over_acceptance_error(numerator.w,denominator.w,numerator.w2,denominator.w2);
                p={numerator.w/denominator.w,e,e};
              }
            } else p=measure(numerator,denominator);
            if(sample=="nominal" && fold=="all")points[key][d.name]=p;
            if(std::isfinite(p.v))file<<','<<p.v<<','<<p.minus<<','<<p.plus;
            else file<<",,,";
          }
          if(sample=="nominal" && fold=="all") {
            for(const std::string quantity:{"T","A","Pair","F"}) {
              const auto& v=c.at(quantity);
              points[key]["neff_"+quantity]=v.w2>0. ? Point{v.w*v.w/v.w2,0.,0.} : Point{};
            }
          }
          file<<'\n';
        }
      }
      // The pT projection includes all truth eta. The restricted eta axis
      // therefore projects to A, not T. Its missing population is T(pT)-A(pT).
      // Every subsequent stage lives entirely inside the mother eta window.
      const auto close=[](double x,double y){return std::abs(x-y)<1.e-8*std::max(1.,std::abs(x));};
      for(const auto& k:metrics){
        const auto& a=total["pt"][k=="T"?"A":k];
        const auto& b=total["eta"][k];
        require(a.raw==b.raw && close(a.w,b.w) && close(a.w2,b.w2),
                "pT / eta projections disagree for "+s+"/"+region+"/"+jet+"/"+k);
      }
      const auto& t=total["pt"]["T"];
      const auto& a=total["pt"]["A"];
      require(t.raw>=a.raw && t.w>=a.w && t.w2>=a.w2,"Negative mother eta flow");
    }
  file.close();
  std::cout<<"Validated "<<checked<<" pT rows and all pT/eta projection sums\n";
  return points;
}

struct Curve {string id,legend,hex;int style;};
struct Group {string id,title;std::vector<Curve> curves;};
const std::vector<Group> families{
 {"stages","Efficiency factor",{{"acceptance","A/T","#1864A1",24},{"tracking","Pair/A","#C35317",21},{"selection","F/Pair","#007554",22},{"efficiency","F/T","#552F96",25}}},
 {"tracking","Pair reconstruction",{{"tracking","Pair/A","#126488",20}}},
 {"effective_counts","N_{eff}",{{"neff_T","T","#1864A1",20},{"neff_A","A","#C35317",24},{"neff_Pair","Pair","#007554",22},{"neff_F","F","#552F96",25}}}};
const std::map<string,string> labels{{"Lambda","#Lambda"},{"LambdaBar","#bar{#Lambda}"},{"Kshort","K^{0}_{S}"},
 {"LbKS","#bar{#Lambda}/K^{0}_{S}"},{"LKS","#Lambda/K^{0}_{S}"},{"pt5_inf","p_{T}^{jet} > 5 GeV"},{"pt10_inf","p_{T}^{jet} > 10 GeV"},
 {"pt5_10","5 < p_{T}^{jet} #leq 10 GeV"},{"all","No jet required"},{"JC","JC  (#DeltaR < 0.4)"},{"OutsideJC","Outside JC  (#DeltaR > 0.4)"},{"PC+","PC+"},{"PC-","PC-"},{"Inclusive","Inclusive"}};
Point get(const Measurements& data,const string& s,const string& region,const string& jet,const string& axis,int bin,const string& metric){
 auto by=[&](const string& h){return data.at({"nominal","all",axis,h,region,jet,bin}).at(metric);};
 if(s!="LKS"&&s!="LbKS")return by(s);
 const double den=by("Kshort").v,nom=by(s=="LKS"?"Lambda":"LambdaBar").v;
 if(!(den>0&&std::isfinite(nom)))return {};
 return {nom/den,0.,0.};
}
void render(const Measurements& data,const fs::path& out,const string& s,const string& jet,const Fields& regions,const Group& group) {
 const bool ratio=s=="LKS"||s=="LbKS";
 string id=group.id+"_"+s+"_"+(regions[0]=="PC+"?"PC":regions[0]);
 const int h=regions.size()==1?650:1080;
 TCanvas canvas(id.c_str(),"",1440,h); canvas.SetCanvasSize(1440,h);
 auto accent=kBlack;
 lfmcplot::mark(.051,1.-28./h,25./h);
 TLatex text;text.SetNDC();text.SetTextFont(42);text.SetTextColor(accent);text.SetTextSize(25./h);
 lfmcplot::label(.41,1.-28./h,labels.at(s)+"   |   "+labels.at(jet),25./h);
 lfmcplot::label(.41,1.-64./h,"A: |#eta_{V^{0}}| < 1.1, no daughter #eta cut   |   |z| #leq 10 cm",22./h);
 text.SetTextSize(20./h);
 const char* errors=ratio?"Central ratios only":group.id=="effective_counts"?"N_{eff} = (#Sigma w)^{2}/#Sigma w^{2}":"Pair/A includes covariance. Wilson intervals except geometric unity.";
 text.DrawLatex(.052,18./h,(std::string("Run 29, 0.5 < p_{T} < 5 GeV. #eta panels conditional on A.   ")+errors).c_str());
 TLegend legend(.16,1.-124./h,group.id=="tracking"?.38:.905,1.-79./h); legend.SetNColumns(group.curves.size());
 legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextFont(42);legend.SetTextSize(23./h);
 std::vector<std::unique_ptr<TGraphAsymmErrors>> keep;

 for(std::size_t i=0;i<regions.size();i++)for(int a=0;a<2;a++){
   canvas.cd();const string axis=a?"eta":"pt";
   const auto& e=edges(axis);
   const double top=1.-128./h,step=(top-47./h)/regions.size();
   auto pad=new TPad(("pad"+std::to_string(i*2+a)).c_str(),"",.5*a,top-(i+1)*step,.5*(a+1),top-i*step);
   pad->SetLeftMargin(.133);pad->SetRightMargin(.038);pad->SetTopMargin(.13);pad->SetBottomMargin(.172);
   pad->SetTicks(1,1);pad->Draw();pad->cd();
   double maximum=0.,minimum=0.;
   const bool counts=group.id=="effective_counts";
   for(const auto& curve:group.curves)for(int b=0;b<int(e.size()-1);++b){
     const auto p=get(data,s,regions[i],jet,axis,b,curve.id);
     if(!std::isfinite(p.v)) continue;
     maximum=std::max(maximum,p.v+p.plus);
     minimum=std::min(minimum,p.v-p.minus);
   }
   if(counts)pad->SetLogy();
   const double hi=counts?std::max(2.,2.*maximum):std::max(1.25,1.13*maximum);
   auto frame=pad->DrawFrame(e.front(),counts?.6:minimum*1.1,e.back(),hi);
   frame->GetYaxis()->SetTitle((ratio?"Efficiency ratio":group.title).c_str());
   frame->GetXaxis()->SetTitle(a?"Truth #eta^{V^{0}}":"Truth p_{T}^{V^{0}}  [GeV]");
   for(auto ax:{frame->GetXaxis(),frame->GetYaxis()}){ax->SetLabelSize(.045);ax->SetTitleSize(.053);ax->SetTitleOffset(1.13);ax->SetNdivisions(507);}
   text.SetTextSize(.058);text.DrawLatex(.135,.911,Form("(%c)   %s",int(97+2*i+a),labels.at(regions[i]).c_str()));
   for(const auto& c:group.curves){
     auto g=std::make_unique<TGraphAsymmErrors>();
     g->SetName((id+"_"+regions[i]+"_"+axis+"_"+c.id).c_str());
     g->SetLineWidth(c.id=="efficiency"?3:2);
     g->SetLineColor(TColor::GetColor(c.hex.c_str()));g->SetMarkerColor(g->GetLineColor());g->SetMarkerStyle(c.style);g->SetMarkerSize(1.22);
     for(int b=0;b<int(e.size()-1);b++){
       auto p=get(data,s,regions[i],jet,axis,b,c.id);
       if(!std::isfinite(p.v))continue;
       int j=g->GetN();double half=(e[b+1]-e[b])/2.;
       g->SetPoint(j,e[b]+half,p.v);g->SetPointError(j,half,half,p.minus,p.plus);
     }
     if(!i&&!a)legend.AddEntry(g.get(),c.legend.c_str(),"lp");
     if(c.id=="acceptance" && (a || lfmcplot::contained(regions[i]))){
       // Only contained cones and in-window eta intervals are unity by construction.
       g->SetLineStyle(2);
       for(int k=0;k<g->GetN();++k){
         TLine line; line.SetLineStyle(2); line.SetLineColor(g->GetLineColor()); line.SetLineWidth(2);
         line.DrawLine(g->GetPointX(k)-g->GetErrorXlow(k),1.,g->GetPointX(k)+g->GetErrorXhigh(k),1.);
       }
     }
     if(g->GetN())g->Draw("P SAME");
     keep.emplace_back(std::move(g));
   }
 }
 canvas.cd();legend.Draw(); lfmcplot::finish(canvas);
 for(auto ext:{".png",".pdf",".root"})canvas.SaveAs((out/(id+ext)).c_str());
 canvas.Clear();
}
}

int main(int argc,char** argv)try{
 if(argc!=3)throw std::invalid_argument("axes_plots TABLES_DIR ARTWORK_DIR");
 lfmcplot::init();
 auto points=read_counts(argv[1]);
 for(const string jet:{"pt5_inf","pt10_inf","pt5_10","all"}){
   auto dir=fs::path(argv[2])/"efficiency_axes"/jet;
   fs::create_directories(dir);
   std::vector<Fields> groups=jet=="all"?std::vector<Fields>{{"Inclusive"}}:std::vector<Fields>{{"JC","OutsideJC"},{"PC+","PC-"}};
   for(auto& regs:groups) for(const string s:{"Lambda","LambdaBar","Kshort","LKS","LbKS"})
     for(auto& group:families)if(group.id=="stages"||(s!="LKS"&&s!="LbKS"))render(points,dir,s,jet,regs,group);
 }
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
