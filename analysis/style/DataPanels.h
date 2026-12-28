#ifndef LFJET_DATA_PANELS_H
#define LFJET_DATA_PANELS_H
#include "LFJetStyle.h"
#include <TCanvas.h>
#include <TGaxis.h>
#include <TDirectory.h>
#include <TH2.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TPad.h>
#include <TSystem.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace lfplot {
inline const char *systemText(bool oo) {
  return oo ? "O+O, #sqrt{s_{NN}} = 200 GeV" : "p+p, #sqrt{s} = 200 GeV";
}
inline const char *categoryTitle(const TString &s){
  if(s=="match") return "Silicon matched";
  if(s=="mix") return "Mixed silicon";
  if(s=="unmatch") return "Silicon unmatched";
  return "All silicon categories";
}
inline void note(double x,double y,const TString &text,double size=.039,int align=12,int color=kBlack){
  TLatex t;t.SetTextSize(size);t.SetTextFont(42);t.SetTextAlign(align);t.SetTextColor(color);t.SetNDC();
  t.DrawLatex(x,y,text);
}
inline void stamp(bool oo,double x=.196,double y=.894,double scale=1){
  note(x,y,"#it{#bf{sPHENIX}} Internal",scale*.044);
  note(x,y-.062*scale,systemText(oo),scale*.038);
}
inline void shared(bool oo,const TString &what,const TString &cuts,double x=.075){
  stamp(oo,x,.958,.90);
  note(.949,.958,what,.035,32);
  note(.949,.902,cuts,.032,32);
}
inline void finish(){
  gPad->RedrawAxis();gPad->Modified();gPad->Update();
}
inline void save(TCanvas &canvas,const TString &path){
  canvas.cd();canvas.Modified();canvas.Update();canvas.SaveAs(path);
  if(gSystem->AccessPathName(path))throw std::runtime_error("Missing plot: "+std::string(path.Data()));
}
inline void panel(TCanvas &c,int i,int nx,int ny,double top=.85){
  c.cd();const double x=double(i%nx)/nx,y=top-(i/nx)*top/ny;
  auto *p=new TPad(Form("pad%d",i),"",x,y-top/ny+1.e-7,x+1./nx-.0001,y);
  p->Draw();p->cd();
}
inline TString unitTitle(TString a){
  a.ReplaceAll("GeV/c^{2}","GeV");a.ReplaceAll("GeV/c","GeV");
  a.ReplaceAll("(GeV)","[GeV]");a.ReplaceAll("(cm)","[cm]");a.ReplaceAll("(rad)","[rad]");
  a.ReplaceAll("pairDCAxy","Pair DCA_{xy}");a.ReplaceAll("pairDCA","Pair DCA");
  a.ReplaceAll("track1PV_DCAxy","Track 1 DCA_{xy} to PV");a.ReplaceAll("track2PV_DCAxy","Track 2 DCA_{xy} to PV");
  a.ReplaceAll("Mother PV DCA StdDev","V^{0} DCA to PV / #sigma");
  a.ReplaceAll("reco_has_zvtx","Valid jet vertex");
  return a;
}
inline TString countTitle(const TH1 &h,TString title){
  auto *axis=h.GetXaxis();
  if(title.Contains("raction")||axis->GetLabels())return title;
  if(axis->GetXbins()->GetSize())return title+" / bin";
  const TString xt=unitTitle(axis->GetTitle());
  TString unit=xt.Contains("[cm]")?" cm":xt.Contains("[rad]")?" rad":xt.Contains("[GeV]")?" GeV":"";
  double w=h.GetBinWidth(1);
  if(unit==" GeV" && w<.01){unit=" MeV";w*=1000.;}
  if(unit.IsNull() && std::abs(w-1)<1.e-9)return title;
  return title+TString::Format(" / %.4g",w)+unit;
}
inline void axes(TH1 &h,const TString &x,const TString &y,bool mini=false){
  TGaxis::SetMaxDigits(3);h.SetStats(false);h.SetTitle("");h.SetFillStyle(0);
  h.GetXaxis()->SetTitle(x);h.GetYaxis()->SetTitle(y);
  for(auto *a:{h.GetXaxis(),h.GetYaxis()}){
    a->SetLabelFont(42);a->SetTitleFont(42);
    a->SetLabelSize(mini?.050:.043);a->SetTitleSize(mini?.052:.046);
    a->SetTitleOffset(mini?1.25:1.36);a->SetLabelOffset(.008);
    if(!a->GetLabels())a->SetNdivisions(505);
    a->CenterTitle();
  }
}
inline void key(const std::vector<TH1*>& v,const std::vector<TString>& labs,double x,double y,double x2,double y2,double sz,int ncol=1){
  TLegend l(x,y,x2,y2);l.SetTextFont(42);l.SetTextSize(sz);l.SetBorderSize(0);l.SetFillStyle(0);
  l.SetNColumns(ncol);l.SetMargin(.22);
  for(size_t j=0;j<v.size();++j)l.AddEntry(v[j],labs.at(j),"pe");
  l.DrawClone();
}
// axis-space for single-panel labels is reserved above all data and errors, including log y.
inline void series(const std::vector<TH1*>& hs,bool log=false,bool mini=false,bool diff=false){
  TH1 &h=*hs.at(0);
  gPad->SetMargin(.169,.052,mini?.175:.164,mini?.151:.052);
  gPad->SetTicks(1,1);
  double lo=0,hi=0;
  for(auto *a:hs)
    for(int b=1;b<=a->GetNbinsX();++b){
      const double y=a->GetBinContent(b),e=a->GetBinError(b);
      hi=std::max(hi,y+e); if(diff)lo=std::min(lo,y-e);
    }
  log=log&&hi>0;
  gPad->SetLogy(log);
  TH1 *frame=static_cast<TH1*>(h.Clone("panel_axis"));frame->SetDirectory(nullptr);
  axes(*frame,unitTitle(h.GetXaxis()->GetTitle()),countTitle(h,diff?"OS #minus LS":h.GetYaxis()->GetTitle()),mini);
  if(log){frame->SetMinimum(.5);frame->SetMaximum(.5*std::pow(std::max(hi/.5,2.),mini?1.08:1.45));}
  else{
    const double span=hi>lo?hi-lo:1.;
    frame->SetMinimum(diff?lo-.08*span:0.);
    frame->SetMaximum(hi>lo?hi+(mini?.13:.50)*span:1.);
  }
  frame->SetBit(TObject::kCanDelete);frame->Draw("AXIS");
  if(diff){
    TLine zero(h.GetXaxis()->GetXmin(),0,h.GetXaxis()->GetXmax(),0);
    zero.SetLineStyle(2);zero.SetLineColor(kGray+2);zero.DrawClone();
  }
  const int cols[]={kBlack,kBlue+1,kRed+1},marks[]={20,25,22};
  for(int j=int(hs.size())-1;j>=0;--j){
    auto *a=hs[j];a->SetMarkerStyle(marks[j]);a->SetLineWidth(2);
    a->SetMarkerSize(mini?.83:1.07);a->SetMarkerColor(cols[j]);a->SetLineColor(cols[j]);
    a->SetStats(false);a->SetFillStyle(0);a->DrawCopy("E1 X0 SAME");
  }
  finish();
}
inline void colorPanel(TH1 &h,bool mini=false,bool log=false,double top=.15){
  gPad->SetMargin(.17,.197,.17,top);gPad->SetTicks(1,1);gPad->SetLogz(log&&h.GetMaximum()>0);
  auto *a=static_cast<TH1*>(h.Clone("color_panel"));a->SetDirectory(nullptr);
  a->GetListOfFunctions()->Clear();
  axes(*a,unitTitle(h.GetXaxis()->GetTitle()),unitTitle(h.GetYaxis()->GetTitle()),mini);
  a->GetZaxis()->SetTitle("");a->GetZaxis()->SetLabelSize(.040);
  if(log && h.GetMaximum()>0)a->SetMinimum(.5);
  a->SetBit(TObject::kCanDelete);a->Draw("COLZ");finish();
}
inline TH1 *hist(TDirectory &d,const TString &k){
  auto *h=d.Get<TH1>(k);if(!h)throw std::runtime_error("Missing "+std::string(k.Data()));
  return h;
}
}

namespace lfplot {
// Layout for a set of previously filled OS and LS candidate distributions.
inline void candidatePages(TDirectory &file,const TString &folder,const TString &tag,
    const TString &prefix,const TString &species,const TString &window,
    const double *edges,bool oo)
{
  gSystem->mkdir(folder,true);
  {
    const TString cat="match";
    TString sample=species+", "+categoryTitle(cat);
    const char *cuts="BC0, |#eta| < 1.1, |z_{PV}| < 10 cm";
    TCanvas grid("candidate_grid","",1910,2250);
    shared(oo,sample,cuts);
    note(.076,.840,"Except for the mass spectrum: "+window,.030);
    TCanvas maps("candidate_maps","",1500,3310);
    shared(oo,sample,cuts);
    note(.076,.847,"Left: opposite sign      Right: like sign      Candidates per bin",.028);
    int n1=0,n2=0;
    TIter it(file.GetListOfKeys());
    while(auto *obj=it()){
      const TString name=obj->GetName();
      if(!name.BeginsWith(prefix+"_")||!name.EndsWith("_"+cat))continue;
      TString image=name;
      image.Remove(image.Length()-cat.Length()-1);  // Drop the ROOT key suffix "_match" in PNG filenames.
      auto *h=hist(file,name),*b=hist(file,name+"_ls");
      if(h->GetDimension()==2){
        TCanvas pair("pair_maps","",1620,837);
        shared(oo,sample,cuts);
        for(int j=0;j<2;++j){
          auto *a=j?b:h;
          TString txt=j?"Like sign":"Opposite sign";
          panel(pair,j,2,1,.84);colorPanel(*a);
          note(.17,.93,Form("(%c)  %s, candidates per bin",'a'+j,txt.Data()),.042);
          const int k=2*n2+j;
          panel(maps,k,2,7,.82);colorPanel(*a,true);
          note(.17,.927,Form("(%c)  %s",'a'+k,txt.Data()),.052);
        }
        save(pair,folder+"/"+image+".png");++n2;
      }else{
        const bool log=name.Contains("_p_")||name.Contains("_pT_")||name.Contains("_PV_DCA_StdDev_");
        const std::vector<TH1*> both{h,b};
        TCanvas c("cand_osls","",1040,848);
        series(both,log);stamp(oo);
        note(.927,.894,sample,.037,32);
        note(.927,.831,cuts,.035,32);
        if(!name.Contains("_mass_"))note(.927,.763,window,.033,32);
        key(both,{"OS","LS"},.184,.721,.546,.796,.038,2);
        save(c,folder+"/"+image+".png");
        panel(grid,n1,3,4,.804);series(both,log,true);
        note(.318,.929,Form("(%c)",'a'+n1),.051);
        key(both,{"OS","LS"},.508,.86,.95,.997,.046,2);++n1;
      }
    }
    if(n1!=12||n2!=7)throw std::runtime_error("Incomplete candidate histograms");
    save(grid,folder+"/"+tag+"_distributions.png");
    save(maps,folder+"/"+tag+"_2Ddistributions.png");
  }
  for(bool sub:{false,true}){
    TCanvas c("mass_grid","",1780,2270);
    shared(oo,species+", silicon matched","BC0, |#eta| < 1.1, |z_{PV}| < 10 cm");
    note(.076,.840,sub?"OS #minus LS, no rescaling":"Unscaled opposite-sign and like-sign pairs",.030);
    for(int i=0;i<8;++i){
      panel(c,i,2,4,.80);
      auto *a=hist(file,prefix+Form("_mass_match_bin%d",i));
      auto *b=hist(file,prefix+Form("_mass_match_ls_bin%d",i));
      if(sub){
        auto *d=static_cast<TH1*>(a->Clone("difference"));d->SetDirectory(nullptr);
        if(d->GetSumw2N()==0)d->Sumw2();
        d->Add(b,-1.);series({d},false,true,true);delete d;
      }else{
        series({a,b},false,true);
        key({a,b},{"OS","LS"},.681,.87,.966,.995,.043,2);
      }
      note(.231,.941,Form("(%c)  %.1f < p_{T} < %.1f GeV",'a'+i,edges[i],edges[i+1]),.043);
    }
    save(c,folder+"/"+tag+"_mass_distributions_ptbins"+(sub?"_os_minus_ls":"")+".png");
  }
}
}

#endif
