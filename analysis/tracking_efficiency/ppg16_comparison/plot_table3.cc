#include <TMarker.h>
// In ppg16_comparison_20261216 with new.5, run with root-config --cflags --libs.
#include <TCanvas.h>
#include <TColor.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLine.h>
#include <TFile.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <sstream>
#include <vector>
#include <stdexcept>
#include <array>
using namespace std;
void caption(double x,double y,const char* msg,double size,int color=1,int font=42,int pos=12) {
 TLatex q;q.SetNDC();q.SetTextFont(font);q.SetTextColor(color);q.SetTextAlign(pos);q.SetTextSize(size);q.DrawLatex(x,y,msg);
}
int main(){
 gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetEndErrorSize(2.2);
 const int ink=TColor::GetColor("#192D3C"),sub=TColor::GetColor("#475F70"),grid=TColor::GetColor("#D9E2E7");
 const int colors[]{ink,TColor::GetColor("#1F6FB4"),TColor::GetColor("#B53523")};
 const int sym[]{20,21,26};
 const char* names[]{"Kshort","LambdaBoth"};
 TGraphErrors g[2][3];
 ifstream in("table3_side_by_side.csv");
 string l;getline(in,l);
 while(getline(in,l)){
  vector<string> r;istringstream is(l);string v;
  while(getline(is,v,','))r.push_back(v);
  if(r.size()!=18)throw runtime_error("Wrong width");
  if(r[0]!="Overleaf_20261019" || (r[7]!=names[0]&&r[7]!=names[1]) || (r[8]!="all"&&r[8]!="absz_lt20"))continue;
  int s=r[7]==names[0]?0:1;
  double x=.5*(stod(r[2])+stod(r[3])),dx=.5*(stod(r[3])-stod(r[2]));
  auto add=[&](int k,double eff,double err){
   auto &q=g[s][k];int i=q.GetN();q.SetPoint(i,x,eff*100.);q.SetPointError(i,dx,err*100.);
  };
  if(r[8]=="all")add(0,stod(r[5]),stod(r[6]));
  double d=stod(r[9]),p=stod(r[11])/d;
  if(!(d>0&&p>0&&p<1&&abs(p-stod(r[15]))<1e-9))throw runtime_error("Invalid numerator");
  add(r[8]=="all"?1:2,p,sqrt(p*(1-p)/d));
 }
 TCanvas c("c_table3","Run 28 vs PPG-16",1750,945);c.SetCanvasSize(1750,945);c.SetFillColor(kWhite);
 caption(.045,.945,"Two-track reconstruction with silicon hits",.046,ink,62);
 caption(.956,.949,"sPHENIX Internal",.028,sub,42,32);
 caption(.045,.883,"Run 28 minimum bias, 20 million events   /   Primary charged decays, |y| < 1   /   Original tracking configuration",.027,sub);
 TFile out("table3_comparison.root","RECREATE");
 for(int k=0;k<3;k++){
  const double x[]={.055,.369,.705};
  const char* t[]={"PPG-16, Table 3","Run 28 MB, all vertices","Run 28 MB, |z_{PV}^{truth}| < 20 cm"};
  TMarker mark(x[k],.81,sym[k]);mark.SetNDC();mark.SetMarkerSize(1.7);mark.SetMarkerColor(colors[k]);mark.DrawClone();
  caption(x[k]+.017,.81,t[k],.026,colors[k],62);
 }
 for(int s=0;s<2;s++){
  c.cd();
  caption(.26+.49*s,.734,s==0?"K_{S}^{0} #rightarrow #pi^{+}#pi^{#minus}":"#Lambda and #bar{#Lambda} #rightarrow p#pi and #bar{p}#pi",.031,ink,62,22);
  auto p=new TPad(Form("p%d",s),"",.006+.494*s,.153,.50+.494*s,.696);
  p->SetLeftMargin(.137);p->SetRightMargin(.058);p->SetBottomMargin(.187);p->SetTopMargin(.025);p->SetFillColor(0);p->Draw();p->cd();
  auto h=p->DrawFrame(.43,0,4.06,22);
  for(auto a:{h->GetXaxis(),h->GetYaxis()}){a->SetTitleFont(42);a->SetLabelFont(42);a->SetTitleSize(.053);a->SetLabelSize(.046);a->SetLabelColor(sub);a->SetTitleColor(ink);a->SetTickLength(.013);}
  h->GetXaxis()->SetTitle("Mother p_{T} (GeV/#it{c})");h->GetXaxis()->SetTitleOffset(1.17);h->GetXaxis()->SetNdivisions(507);
  h->GetYaxis()->SetTitle("Passing fraction (%)");h->GetYaxis()->SetTitleOffset(1.06);h->GetYaxis()->SetNdivisions(504);
  for(int j=5;j<=20;j+=5){TLine ln(.43,j,4.06,j);ln.SetLineColor(grid);ln.DrawClone();}
  for(int k=0;k<3;k++){
   auto &q=g[s][k];if(q.GetN()!=16)throw runtime_error("incomplete plot");
   q.SetName(Form("%s_%d",names[s],k));q.SetLineColor(colors[k]);q.SetLineWidth(2);q.SetMarkerColor(colors[k]);q.SetMarkerStyle(sym[k]);q.SetMarkerSize(k==2?1.55:1.23);
   q.Draw("P SAME");q.Write();
  }
  p->RedrawAxis();
 }
 c.cd();
 caption(.044,.111,"Run 28 requires two distinct tracks, each with >15 contributing clusters and a silicon hit. The reconstructed daughter p_{T} and KF cuts differ.",.021,sub);
 caption(.044,.061,"Reference: PPG-16 note, 19 Oct 2026, Table 3 (#Lambda^{0} column). Run 28 combines both charges. Vertical bars show reference errors or binomial estimates.",.020,sub);
 c.Write();c.SaveAs("table3_comparison.png");c.SaveAs("table3_comparison.pdf");out.Close();
}
