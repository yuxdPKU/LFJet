#pragma once
#include "LFJetStyle.h"
#include <TCanvas.h>
#include <TLatex.h>
#include <TH1.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TStyle.h>
#include <string>

// Only layout and common labels live here. All physics inputs and binning stay
// in the corresponding Run 29 plotting routines.
namespace lfmcplot {
inline void init() {
  lfplot::init();
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetPalette(kBird);
  gStyle->SetEndErrorSize(0);
}
inline void label(double x, double y, const std::string& value, double size, int align=12) {
  TLatex t;
  t.SetNDC();
  t.SetTextAlign(align);
  t.SetTextSize(size);
  t.SetTextFont(42);
  t.DrawLatex(x, y, value.c_str());
}
inline void mark(double x, double y, double size, bool mc=true) {
  label(x,y,mc?"#it{#bf{sPHENIX}} Simulation Internal":"#it{#bf{sPHENIX}} Internal",size);
  label(x,y-1.40*size,"p+p, #sqrt{s} = 200 GeV",.91*size);
}
inline void finish(TVirtualPad& pad) {
  bool frame=false;
  for(auto *o:*pad.GetListOfPrimitives()) {
    if(auto* child=dynamic_cast<TVirtualPad*>(o)) finish(*child);
    if(auto* key=dynamic_cast<TLegend*>(o)){
      key->SetFillStyle(0);
      key->SetBorderSize(0);
      key->SetTextFont(42);
    }
    if(auto* h=dynamic_cast<TH1*>(o)) {
      frame=true;
      h->SetStats(false);
      for(auto* axis:{h->GetXaxis(),h->GetYaxis(),h->GetZaxis()}){
        axis->SetLabelFont(42);
        axis->SetTitleFont(42);
      }
    }
  }
  pad.cd();
  pad.SetGrid(0,0);
  pad.SetTicks(1,1);
  if(frame)pad.RedrawAxis();
  pad.Modified();
  pad.Update();
}
}
