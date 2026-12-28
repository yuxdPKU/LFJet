#include "../../style/MC29Style.h"
#include <TStyle.h>
#include "efficiency_by_cone.C"
#include "../ratio/extra_ratios.C"

namespace {
using namespace lfjet_cone_plots;
using RegionData=std::map<std::string,std::array<std::map<std::pair<double,double>,std::array<double,2>>,3>>;
void effective_counts(const fs::path& p, const fs::path& target, const std::string& jet, bool z){
 const std::string lo=z?"z_low":"pt_low", hi=z?"z_high":"pt_high";
 RegionData counts;
 for(auto& r:lfmc::read_csv(p.string(),{"sample","fold","species","region","jet",lo,hi,"F","sumw2_F"})){
   if(!in_scope(r,"nominal",jet))continue;
   auto found=std::find(names.begin(),names.end(),r.at("species"));
   if(found==names.end())continue;
   auto& a=counts[r.at("region")][found-names.begin()][{lfmc::as_double(r.at(lo)),lfmc::as_double(r.at(hi))}];
   int i=0;for(auto k:{"F","sumw2_F"})a[i++]+=lfmc::as_double(r.at(k));
 }
 for(const auto& cone:cones){
  auto& m=counts.at(cone.name);
  const auto key=std::string("effective_selected_")+cone.filename+(z?"_z":"_pt");
  TCanvas canvas(key.c_str(),"",1440,760);
  canvas.SetCanvasSize(1440,760);
  canvas.SetMargin(.16,.05,.16,.052);
  double top=0;
  double xmin=1e10,xmax=-1e10;
  std::array<TGraphAsymmErrors,3> graphs;
  for(size_t s=0;s<3;++s){
   auto& g=graphs[s];
   g.SetMarkerStyle(20+s);g.SetMarkerSize(1.4);g.SetLineWidth(2);
   int color=std::array<int,3>{{kRed+1,kAzure+2,kViolet+2}}[s];
   g.SetMarkerColor(color);g.SetLineColor(color);
   for(auto& [bin,n]:m[s]){
    xmin=std::min(xmin,bin.first);xmax=std::max(xmax,bin.second);
    if(n[0]<=0.)continue;
    if (n[1]<=0.) continue;
    const double neff=n[0]*n[0]/n[1];
    g.SetPoint(g.GetN(),(bin.first+bin.second)*.5,neff);
    top=std::max(top,neff);
   }
  }
  if(!(xmin<xmax))continue;
  auto *h=canvas.DrawFrame(xmin,0,xmax,std::max(.02,1.65*top));
  h->GetXaxis()->SetTitle(z?"Truth V^{0} production z [cm]":"Truth V^{0} p_{T} [GeV]");
  h->GetYaxis()->SetTitle("N_{eff}(F)");
  h->GetYaxis()->SetTitleOffset(1.22);
  TLegend keybox(.6,.79,.933,.92);keybox.SetTextSize(.04);keybox.SetBorderSize(0);keybox.SetNColumns(3);
  for(size_t s=0;s<3;++s)if(graphs[s].GetN()){graphs[s].Draw("P SAME");keybox.AddEntry(&graphs[s],labels[s],"p");}
  keybox.Draw();
  lfmcplot::mark(.19,.889,.039);
  lfmcplot::label(.19,.769,subtitle(cone,jet),.034);
  lfmcplot::label(.19,.713,"A: |#eta_{V^{0}}| < 1.1, no daughter #eta cut. N_{eff} = (#Sigma w)^{2}/#Sigma w^{2}",.029);
  if(top<=0.)title(.5,.45,"No supported bins",.042);
  save(canvas,target/key);
 }
}
}
int main(int argc,char **argv) try {
 if(argc!=4)return 2;
 gROOT->SetBatch(true);gStyle->SetOptStat(0);
 const fs::path input(argv[2]),out(argv[3]);
 fs::create_directories(out);
 if(std::string(argv[1])=="data"){
   extra_ratios(argv[2],argv[3],false);
   return 0;
 }
 // The efficiency mode reads bins.csv only. It never consumes PV z tables from an earlier production.
 const bool efficiencies_only=std::string(argv[1])=="efficiency";
 if(!efficiencies_only && std::string(argv[1])!="mc")return 2;
 lfmcplot::init();
 for(const std::string jet:{"pt5_inf","pt10_inf"}){
  const fs::path dir=out/jet;
  efficiency_grid(argv[2],dir.c_str(),"nominal",jet.c_str());
  efficiency_by_cone(argv[2],dir.c_str(),"nominal",jet.c_str(),!efficiencies_only);
  auto panels=read_efficiency(input/"bins.csv","nominal",jet);
  for(const auto& cone:cones){
   for(int s=0;s<3;s++){
     const std::string key=std::string(cone.filename)+"_"+lfjet_grid::species[s];
     auto& data=panels.at(cone.name)[s];
     double top=s==2?1.2:1.04;
     if(s==2)for(auto& bin:data)for(auto& point:bin)if(point.valid())top=std::max(top,1.14*point.value);
     int w=1080,h=780;
     TCanvas c(key.c_str(),"",w,h);c.SetCanvasSize(w,h);
     lfjet_grid::single_panel(c,data,s,cone.name,jet,top);
     save(c,dir/key);
   }
  }
  if(efficiencies_only)continue;
  effective_counts(input/"outside_pt_counts.csv",dir,jet,false);
  effective_counts(input/"pvz_counts.csv",dir,jet,true);
 }
 return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<std::endl;return 1;}
