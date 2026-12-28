// Run from LFJet/analysis with the merge, match, completed fit/R04 and NEW output paths.
// No mass-window cuts or fit-quality cuts. Counts include background, never net yields.
#include "../include/mass_fit_results.h"
#include "../style/LFJetStyle.h"
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMarker.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace lfjet_mass_panels {
namespace fs=std::filesystem;
inline void text(double x,double y,const TString &msg,double size,int align=12,int color=kBlack) {
  TLatex t;t.SetNDC();t.SetTextAlign(align);t.SetTextFont(42);t.SetTextSize(size);t.SetTextColor(color);
  t.DrawLatex(x,y,msg);
}
template<typename Accessor, typename Edges>
void draw(int run,const fs::path& dst,Accessor hist,const Edges& edges){
  const int blue=TColor::GetColor("#1865aa");
  TCanvas canvas("run_spectra","In-jet V0 mass spectra",2190,2750);
  canvas.SetCanvasSize(2190,2750);
  text(.047,.980,"#it{#bf{sPHENIX}} Internal",.017);
  text(.047,.958,"p+p, #sqrt{s} = 200 GeV",.014);
  text(.047,.938,Form("Run %d   /   ana591",run),.0125);
  text(.315,.978,"Leading anti-#it{k}_{T} jet,  #it{R} = 0.4,  #it{p}_{T}^{jet} > 5 GeV",.013);
  text(.315,.956,"|#eta_{jet}| #leq 0.7,   #Delta#it{R}(V^{0}, jet) < 0.4,   |#eta_{V^{0}}| < 1.1",.0125);
  text(.315,.936,"BC0, silicon match,  |#it{z}_{PV}| < 10 cm",.0125);
  TMarker os(0,0,20),ls(0,0,25);
  os.SetMarkerSize(1.65);ls.SetMarkerSize(1.8);ls.SetMarkerColor(blue);
  TLegend leg(.769,.935,.974,.984);
  leg.SetTextFont(42);leg.SetTextSize(.0128);leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetMargin(.18);
  leg.AddEntry(&os,"Opposite sign (OS)","p");leg.AddEntry(&ls,"Like sign (LS)","p");leg.Draw();
  for(int s=0;s<2;++s){
    const double top=s==0?.907:.463;
    canvas.cd();
    text(.046,top,s?"#bf{#Lambda + #bar{#Lambda}}    #rightarrow   p#pi^{-} + charge conjugate":"#bf{K^{0}_{S}}    #rightarrow   #pi^{+}#pi^{-}",.014);
    text(.964,top,s?"Candidates / 1 MeV":"Candidates / 4 MeV",.0128,32);
    for(int i=0;i<9;++i){
      canvas.cd();
      const double left=.006+(i%3)*.3285;
      const double high=top-.010-(i/3)*.1327;
      auto *p=new TPad(Form("pad_%d_%d",s,i),"",left,high-.1327,left+.328,high);
      p->SetMargin(.138,.053,.196,.175);p->SetTicks(1,1);p->Draw();p->cd();
      TH1D a(hist(s,i,false)), b(hist(s,i,true));
      double maxval=0.;
      for(auto *h:{&a,&b}){
        h->SetDirectory(nullptr);
        const double before=h->Integral(0,h->GetNbinsX()+1);
        h->Rebin(4);
        if(before!=h->Integral(0,h->GetNbinsX()+1) || std::abs(h->GetBinWidth(1)*1000.-(s?1.:4.))>1.e-7)
          throw std::runtime_error("Mass binning or count mismatch");
        for(int j=1;j<=h->GetNbinsX();++j){
          const double v=h->GetBinContent(j),err=h->GetBinError(j);
          if(std::abs(err*err-v)>1.e-6)throw std::runtime_error("Unexpected statistical uncertainty");
          maxval=std::max(maxval,v+err);
        }
        h->SetStats(false);h->SetTitle("");h->SetLineWidth(2);h->SetFillStyle(0);
        h->GetXaxis()->SetTitle(s?"#it{m}(p#pi) [GeV]":"#it{m}(#pi#pi) [GeV]");
        h->GetYaxis()->SetTitle("");h->GetXaxis()->SetNdivisions(505);h->GetYaxis()->SetNdivisions(505);
        for(auto *axis:{h->GetXaxis(),h->GetYaxis()}){
          axis->SetLabelFont(42);axis->SetTitleFont(42);axis->SetLabelSize(.056);axis->SetTitleSize(.057);
          axis->SetLabelColor(kBlack);axis->SetTitleColor(kBlack);axis->SetAxisColor(kBlack);
        }
        h->GetXaxis()->SetLabelOffset(.014);h->GetYaxis()->SetLabelOffset(.012);
        h->GetXaxis()->SetTitleOffset(1.20);
      }
      a.SetMinimum(0);a.SetMaximum(maxval?maxval*1.13:1.);
      a.SetMarkerStyle(20);a.SetMarkerSize(1.08);a.SetMarkerColor(kBlack);a.SetLineColor(kBlack);
      b.SetMarkerStyle(25);b.SetMarkerSize(1.18);b.SetMarkerColor(blue);b.SetLineColor(blue);
      a.DrawCopy("AXIS");b.DrawCopy("E1 X0 SAME");a.DrawCopy("E1 X0 SAME");
      TString caption=i?Form("%.1f < #it{p}_{T} < %.1f GeV",edges[i-1],edges[i]):"All V^{0} #it{p}_{T}";
      text(.133,.916,Form("(%c)  %s",'a'+9*s+i,caption.Data()),.061);
      text(.95,.916,Form("OS %d    LS %d",int(a.Integral()),int(b.Integral())),.055,32);
      if(!maxval)text(.545,.50,"No candidates",.058,22,kGray+2);
      p->RedrawAxis();p->Modified();p->Update();
    }
  }
  canvas.cd();
  text(.046,.017,"All #it{p}_{T} includes candidates outside the eight bins. OS and LS are unscaled. Error bars show statistical uncertainties.",.011);
  canvas.Modified();canvas.Update();canvas.SaveAs(dst.c_str());
  if(!fs::exists(dst)||fs::file_size(dst)<2000)throw std::runtime_error("Failed to write "+dst.string());
}
} // namespace lfjet_mass_panels
#include <filesystem>
#include <stdexcept>

namespace run_v0_qa {
using namespace lambda_ks_jet;
namespace fs = std::filesystem;
using HistPair = MassSpectra::OsLs;

HistPair& spectrum(MassSpectra& s, int i) { return i == 0 ? s.integrated : s.bins.at(i-1); }
void draw(MassSpectra& k,MassSpectra& l,int run,const fs::path& dst){
  auto get=[&](int s,int i,bool like)->const TH1D&{
    auto &pair=spectrum(s?l:k,i);
    return like?pair.like_sign:pair.opposite_sign;
  };
  lfjet_mass_panels::draw(run,dst,get,v0_pt_edges);
}

void compare(const TH1D& test,TFile& f,const TString& key){
  auto *ref=f.Get<TH1D>(key);
  if(!ref || test.GetNbinsX()!=ref->GetNbinsX()) throw std::runtime_error("Cannot verify "+std::string(key));
  for(int i=0;i<=test.GetNbinsX()+1;++i)
    if(test.GetBinContent(i)!=ref->GetBinContent(i))throw std::runtime_error("Mismatch: "+std::string(key)+" bin "+std::to_string(i));
}
}
void plot_run_v0_masses(const char* merged,const char* matched,const char* fitR04,const char* output,const char* previous=nullptr){
  using namespace run_v0_qa;
  lfplot::init();
  const fs::path path(output);fs::create_directories(path);
  const TString pattern=matched_file_pattern(merged,matched);
  const TString runFile=TString(merged)+"/runs.txt";
  const auto runs=read_run_list("plot_run_v0_masses",runFile.Data(),merged);
  if(runs.empty())throw std::runtime_error("Empty run list");
  // Optional restart reads only complete sets of raw OS/LS histograms.
  // Always use the same inputs for this option. All bins are revalidated below.
  std::unique_ptr<TFile> prior;
  if(previous && *previous) {
    prior.reset(TFile::Open(previous,"READ"));
    if(!prior || prior->IsZombie() || prior->TestBit(TFile::kRecovered))throw std::runtime_error("Invalid restart file");
  }
  TFile out((path/"spectra.root").c_str(),"RECREATE");if(out.IsZombie())throw std::runtime_error("Cannot create spectra.root");
  std::ofstream summary(path/"counts.csv");
  summary<<"run,species,bin,pt_low,pt_high,os,ls\n";
  MassSpectra kt({0,8},true,MassFitData::Binned),lt({0,8},false,MassFitData::Binned);
  for(int run:runs){
    auto *folder=out.mkdir(Form("run_%d",run));
    MassSpectra k({0,8},true,MassFitData::Binned),l({0,8},false,MassFitData::Binned);
    auto *cache=prior?prior->GetDirectory(Form("run_%d",run)):nullptr;
    if(cache && cache->GetListOfKeys()->GetEntries()!=36)cache=nullptr;
    for(bool isK:{true,false}){
      auto &sp=isK?k:l;
      auto &total=isK?kt:lt;
      if(!cache && !visit_matched_candidates("plot_run_v0_masses",pattern,{run},isK,4,.4,
          [&](const MassPair &pair){
            if(pair.region!=JetRegion::InJet||pair.candidate.silicon!=SiliconCategory::Match)return;
            sp.fill(pair);total.fill(pair);
          }))throw std::runtime_error("Cannot process "+std::to_string(run));
      for(int i=0;i<=8;++i){
        auto &vals=spectrum(sp,i);
        TString key=i?Form("pt_%03d",i-1):"all_v0_pt";
        if(cache){
          auto &sum=spectrum(total,i);
          for(bool like:{false,true}){
            auto *saved=cache->Get<TH1D>(TString(isK?"ks_":"lambda_")+(like?"ls_":"os_")+key);
            if(!saved || !(like?vals.like_sign:vals.opposite_sign).Add(saved) ||
               !(like?sum.like_sign:sum.opposite_sign).Add(saved))throw std::runtime_error("Invalid histogram cache");
          }
        }
        folder->cd();
        vals.opposite_sign.Write((isK?"ks_os_":"lambda_os_")+key);
        vals.like_sign.Write((isK?"ks_ls_":"lambda_ls_")+key);
        summary<<run<<","<<(isK?"Kshort":"LambdaBoth")<<","<<key<<",";
        if(i)summary<<v0_pt_edges[i-1]<<","<<v0_pt_edges[i];else summary<<",";
        summary<<","<<vals.opposite_sign.Integral()<<","<<vals.like_sign.Integral()<<"\n";
      }
    }
    folder->SaveSelf(true);out.Flush();summary.flush();
    draw(k,l,run,path/("run_"+std::to_string(run)+".png"));
    std::cout<<"RUN_OK "<<run<<" "<<k.integrated.entries()<<" "<<l.integrated.entries()<<std::endl;
  }
  out.cd();write_jet_mass_metadata(pattern,runs,4,.4);out.Close();
  for(bool isK:{true,false}){
    TFile f(Form("%s/%s_fits.root",fitR04,isK?"ks":"lambda"));
    for(int i=0;i<=8;++i){
      auto &vals=spectrum(isK?kt:lt,i);
      const TString key=TString("in_jet/match/")+(isK?"":"Combined/")+(i?Form("pt_%03d",i-1):"all_v0_pt")+"/";
      compare(vals.opposite_sign,f,key+"mass_spectrum");
      compare(vals.like_sign,f,key+"mass_spectrum_likesign");
    }
  }
  std::cout<<"VERIFIED "<<runs.size()<<" runs, both signs and all mass bins"<<std::endl;
}
