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
  {"acceptance","A","T"},{"tracking","M","A"},{"selection","K","M"},
  {"inside_efficiency","K","T"},{"efficiency","F","T"},
  {"pair_over_generated","M","T"},{"silicon_over_accepted","S","A"},
  {"silicon_bc0_over_accepted","S0","A"},{"outside_over_generated","F-K","T"},
  {"outside_fraction","F-K","F"},{"pair_outside_over_generated","Pair-M","T"}};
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
          }
          for(auto [u,v]:{std::pair<string,string>{"F","K"},{"Pair","M"}}){
            const auto& a=c[u];const auto& b=c[v];
            c[u+"-"+v]={a.raw-b.raw,a.w-b.w,a.w2-b.w2};
          }
          for(const auto& d:definitions){
            auto p=measure(c.at(d.top),c.at(d.bottom));
            if(sample=="nominal" && fold=="all")points[key][d.name]=p;
            if(std::isfinite(p.v))file<<','<<p.v<<','<<p.minus<<','<<p.plus;
            else file<<",,,";
          }
          file<<'\n';
        }
      }
      for(auto& k:metrics){
        auto a=total["pt"][k],b=total["eta"][k];
        require(a.raw==b.raw&&std::abs(a.w-b.w)<1.e-9*std::max(1.,a.w),"pT / eta projections disagree for "+s+"/"+region+"/"+k);
      }
    }
  file.close();
  std::cout<<"Validated "<<checked<<" pT rows and all pT/eta projection sums\n";
  return points;
}

struct Curve {string id,legend,hex;int style;};
struct Group {string id,title;std::vector<Curve> curves;};
const std::vector<Group> families{
 {"stages","Efficiency",{{"acceptance","A/T","#2972B0",20},{"tracking","M/A","#CC7118",21},{"selection","K/M","#177958",22},{"inside_efficiency","K/T","#383479",23},{"efficiency","F/T","#A32848",24}}},
 {"tracking","Pair efficiency",{{"tracking","M/A","#126488",20},{"pair_over_generated","M/T","#CC7118",21},{"silicon_over_accepted","Si/A","#177958",22},{"silicon_bc0_over_accepted","Si+BC0/A","#753E85",23}}},
 {"boundary","Fraction",{{"outside_over_generated","(F-K)/T","#126488",20},{"outside_fraction","(F-K)/F","#CC7118",21},{"pair_outside_over_generated","(Pair-M)/T","#177958",22}}}};
const std::map<string,string> labels{{"Lambda","#Lambda"},{"LambdaBar","#bar{#Lambda}"},{"Kshort","K^{0}_{S}"},
 {"LbKS","#bar{#Lambda}/K^{0}_{S}"},{"LKS","#Lambda/K^{0}_{S}"},{"pt5_inf","p_{T}^{jet} > 5 GeV/c"},{"pt10_inf","p_{T}^{jet} > 10 GeV/c"},
 {"pt5_10","5 < p_{T}^{jet} #leq 10 GeV/c"},{"all","No jet required"},{"JC","JC  (#DeltaR < 0.4)"},{"OutsideJC","Outside JC  (#DeltaR > 0.4)"},{"PC+","PC+"},{"PC-","PC-"},{"Inclusive","Inclusive"}};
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
 const int h=regions.size()==1?525:900;
 TCanvas canvas(id.c_str(),"",1440,h); canvas.SetCanvasSize(1440,h);
 auto accent=TColor::GetColor("#172F47");
 TLatex text;text.SetNDC();text.SetTextFont(42);text.SetTextColor(accent);text.SetTextSize(32./h);
 text.DrawLatex(.055,1.-40./h,("Run 29   |   "+labels.at(s)+"   |   "+labels.at(jet)).c_str());
 text.SetTextSize(22./h);
 text.DrawLatex(.055,19./h,"Truth V^{0}   |   0.5 < p_{T} < 5 GeV/c   |   |#eta| < 1.1   |   Weighted MC   |   Points omitted for zero denominators");
 TLegend legend(.465,1.-60./h,.97,1.-8./h); legend.SetNColumns(group.curves.size());
 legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextFont(42);legend.SetTextSize(23./h);
 std::vector<std::unique_ptr<TGraphAsymmErrors>> keep;

 double maximum=0;
 for(const auto& reg:regions)for(const string axis:{"pt","eta"})for(const auto& c:group.curves)
   for(int b=0;b<int(edges(axis).size()-1);b++){
     auto p=get(data,s,reg,jet,axis,b,c.id);
     if(std::isfinite(p.v))maximum=std::max(maximum,p.v+p.plus);
   }
 const double hi=ratio?std::max(1.26,1.13*maximum):std::clamp(1.18*maximum,.05,1.15);
 for(std::size_t i=0;i<regions.size();i++)for(int a=0;a<2;a++){
   canvas.cd();const string axis=a?"eta":"pt";
   const auto& e=edges(axis);
   const double top=1.-65./h,step=(top-47./h)/regions.size();
   auto pad=new TPad(("pad"+std::to_string(i*2+a)).c_str(),"",.5*a,top-(i+1)*step,.5*(a+1),top-i*step);
   pad->SetLeftMargin(.133);pad->SetRightMargin(.038);pad->SetTopMargin(.13);pad->SetBottomMargin(.172);
   pad->SetTicks(1,1);pad->SetGridy();pad->Draw();pad->cd();
   auto frame=pad->DrawFrame(e.front(),0,e.back(),hi);
   frame->GetYaxis()->SetTitle((ratio?"Efficiency ratio":group.title).c_str());
   frame->GetXaxis()->SetTitle(a?"Truth #eta^{V^{0}}":"Truth p_{T}^{V^{0}}  [GeV/c]");
   for(auto ax:{frame->GetXaxis(),frame->GetYaxis()}){ax->SetLabelSize(.045);ax->SetTitleSize(.053);ax->SetTitleOffset(1.13);ax->SetNdivisions(507);}
   text.SetTextSize(.058);text.DrawLatex(.135,.911,labels.at(regions[i]).c_str());
   if(ratio){TLine line;line.SetLineStyle(2);line.SetLineColor(accent);line.DrawLine(e.front(),1,e.back(),1);}
   for(const auto& c:group.curves){
     auto g=std::make_unique<TGraphAsymmErrors>();
     g->SetName((id+"_"+regions[i]+"_"+axis+"_"+c.id).c_str());
     g->SetLineWidth(c.id=="efficiency"||c.id=="inside_efficiency"?3:2);
     g->SetLineColor(TColor::GetColor(c.hex.c_str()));g->SetMarkerColor(g->GetLineColor());g->SetMarkerStyle(c.style);g->SetMarkerSize(1.22);
     for(int b=0;b<int(e.size()-1);b++){
       auto p=get(data,s,regions[i],jet,axis,b,c.id);
       if(!std::isfinite(p.v))continue;
       int j=g->GetN();double half=(e[b+1]-e[b])/2.;
       g->SetPoint(j,e[b]+half,p.v);g->SetPointError(j,half,half,p.minus,p.plus);
     }
     if(!i&&!a)legend.AddEntry(g.get(),c.legend.c_str(),"lp");
     if(g->GetN())g->Draw("P SAME");
     keep.emplace_back(std::move(g));
   }
 }
 canvas.cd();legend.Draw();
 for(auto ext:{".png",".pdf",".root"})canvas.SaveAs((out/(id+ext)).c_str());
 canvas.Clear();
}
}

int main(int argc,char** argv)try{
 if(argc!=3)throw std::invalid_argument("axes_plots TABLES_DIR ARTWORK_DIR");
 gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetEndErrorSize(2);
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
