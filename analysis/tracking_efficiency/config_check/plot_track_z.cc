// Equal-width |z| profiles on matched Jet20 input events. Input track z is
// SvtxTrack_v4::get_z(), i.e. the fitted position at path length 0, in cm.
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TPad.h>
#include <TStyle.h>
#include <array>
#include <fstream>
#include <filesystem>
#include <map>
#include <string>
#include <sstream>
#include <vector>
#include <iostream>
#include <cmath>
#include <stdexcept>
namespace fs=std::filesystem;
using namespace std;
vector<string> fields(string x) {
 istringstream s(x); vector<string> v; string q;
 while(getline(s,q,',')) v.push_back(q);
 return v;
}
int main(int argc,char**argv)try{
 if(argc!=2)throw runtime_error("plot_track_z RESULTS");
 const fs::path dir=argv[1];
 gROOT->SetBatch(true);
 gStyle->SetOptStat(0);
 gStyle->SetTextFont(42);
 auto summary=ifstream(dir/"csv/paired_events.csv");
 string line;
 getline(summary,line);
 map<int,double> events;
 while(getline(summary,line)){const auto r=fields(line);events.emplace(stoi(r[0]),stod(r[1]));}
 const int n=events.size();if(!n)throw runtime_error("empty sample");
 vector<TH1D*> hist;
 string arms[]{"old","new"};
 string cuts[]{"all","silicon"};
 string title[]{"All fitted tracks","At least one MVTX and one INTT cluster"};
 int colors[]{TColor::GetColor("#7d0010"),TColor::GetColor("#006ca2")};
 for(int i=0;i<2;i++)
  for(int j=0;j<2;j++){
    auto* h=new TH1D((cuts[j]+"_"+arms[i]).c_str(),";|z| of fitted track at path length 0 (cm);Tracks per 5 cm",24,0,120);
    h->SetDirectory(nullptr);h->SetLineWidth(3);h->SetMarkerStyle(i?25:20);h->SetMarkerSize(1.25);h->SetLineColor(colors[i]);h->SetMarkerColor(colors[i]);
    h->GetXaxis()->SetTitleSize(.046); h->GetYaxis()->SetTitleSize(.046);
    h->GetXaxis()->SetLabelSize(.04);h->GetYaxis()->SetLabelSize(.04);
    h->GetXaxis()->SetTitleOffset(1.25);h->GetYaxis()->SetTitleOffset(1.38);hist.push_back(h);
  }
 auto tracks=ofstream(dir/"csv/track_absz_5cm.csv");
 tracks<<"arm,lo_cm,hi_cm,n_tracks,n_si\n";
 for(int i=0;i<2;i++){
  auto f=ifstream(dir.parent_path()/arms[i]/"tracks.csv");
  if(!f)throw runtime_error("missing tracks");
  getline(f,line);
  while(getline(f,line)){
    auto r=fields(line);
    if(!events.count(stoi(r.at(0))))continue;
    const double z=abs(stod(r.at(4)));if(!isfinite(z))throw runtime_error("nonfinite track z");
    hist[2*i]->Fill(z);
    if(stoi(r.at(9))>=1&&stoi(r.at(10))>=1)hist[2*i+1]->Fill(z);
  }
  for(int b=1;b<=24;b++)
   tracks<<arms[i]<<','<<(b-1)*5<<','<<b*5<<','<<hist[2*i]->GetBinContent(b)<<','<<hist[2*i+1]->GetBinContent(b)<<'\n';
  for(int j=0;j<2;++j)if(hist[2*i+j]->GetBinContent(25)>0)throw runtime_error("track past 120 cm");
  cout<<arms[i]<<" "<<hist[2*i]->GetEntries()<<" tracks, "<<hist[2*i]->Integral(5,24)<<" past 20 cm; "<<hist[2*i+1]->GetEntries()<<" with Si, "<<hist[2*i+1]->Integral(5,24)<<" past 20 cm\n";
 }
 tracks.close();
 TCanvas c("cz","",1800,780);
 TLatex text;text.SetNDC();text.SetTextFont(62);text.SetTextSize(.044);text.DrawLatex(.035,.929,"Track position in matched Run 28 events");
 text.SetTextFont(42);text.SetTextSize(.030);text.DrawLatex(.035,.874,("PYTHIA Jet20   /   "+to_string(n)+" events per configuration   /   no jet cut or cross-section weight").c_str());
 for(int j=0;j<2;j++){
   c.cd();
   auto* pad=new TPad(("p"+to_string(j)).c_str(),"",.005+.495*j,.09,.493+.495*j,.817);
   pad->SetLeftMargin(.146);pad->SetRightMargin(.036);pad->SetTopMargin(.07);pad->SetBottomMargin(.16);pad->SetTicks(1,1);pad->Draw();pad->cd();
   TH1D* old=hist[j];TH1D* now=hist[2+j];
   old->SetMinimum(0);old->SetMaximum(max(old->GetMaximum(),now->GetMaximum())*1.17);
   old->Draw("HIST");now->Draw("HIST SAME");old->Draw("P SAME");now->Draw("P SAME");
   auto *l=new TLegend(.49,.765,.947,.91);l->SetFillStyle(0);l->SetBorderSize(0);l->SetTextFont(42);l->SetTextSize(.034);
   for (int i=0;i<2;i++)l->AddEntry(hist[2*i+j],(string(i?"New, streaming off":"Old, streaming on")+"  ("+to_string(int(hist[2*i+j]->GetEntries()))+")").c_str(),"lp");
   l->Draw();text.SetTextFont(62);text.SetTextSize(.045);text.DrawLatex(.143,.959,title[j].c_str());
 }
 c.cd();text.SetTextFont(42);text.SetTextSize(.026);text.DrawLatex(.035,.034,"Each track contributes once. This coordinate differs from the generated primary vertex and the crossing-finder intercept.");
 for(const char* ext:{".png",".pdf"})c.Print((dir/("track_z"+string(ext))).c_str());
 TFile output((dir/"track_z.root").c_str(),"CREATE");if(output.IsZombie())throw runtime_error("existing ROOT file");
 for(auto *h:hist)h->Write();
 c.Write();output.Close();return 0;
}catch(exception& e){cerr<<e.what()<<"\n";return 1;}
