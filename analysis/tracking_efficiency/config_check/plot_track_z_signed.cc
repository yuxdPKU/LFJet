// Signed z of all fitted tracks at path length zero, and the same distribution
// for tracks with at least one MVTX and one INTT cluster on the track.
// Usage: plot_track_z_signed REVIEW_DIR FRESH_OUTPUT_DIR
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
namespace {
using std::string;
using Bins = std::array<double, 2>;
constexpr int low = -120, step = 5, nbins = 48;
constexpr int high = low + step*nbins;
const std::array<string, 2> arms = {"old", "new"};
const std::array<string, 2> names = {"all", "silicon"};

void check(bool condition, const string& why) {
  if (!condition) throw std::runtime_error(why);
}
std::vector<string> fields(string line) {
  if (!line.empty() && line.back()=='\r') line.pop_back();
  std::istringstream in(line);
  std::vector<string> out;
  for (string f; std::getline(in, f, ',');) out.push_back(f);
  return out;
}
using Hists = std::array<std::array<std::unique_ptr<TH1D>,2>,2>;
struct Sides {
  long negative{}, zero{}, positive{};
  long total() const { return negative+zero+positive; }
  void add(double z) { if(z<0) ++negative; else if(z>0) ++positive; else ++zero; }
};
void read(const fs::path& dir, const fs::path& out, Hists& hist) {
  std::ifstream in(dir/"csv/paired_events.csv");
  string line;
  check(bool(std::getline(in,line)), "No event header");
  const auto cols=fields(line);
  check(cols.at(0)=="event" && cols.at(9)=="old_track" && cols.at(10)=="new_track", "Event schema changed");
  std::map<int,std::array<int,2>> counts;
  while (std::getline(in,line)) {
    const auto r=fields(line);
    int event=std::stoi(r.at(0));
    check(event>=1 && event<=210 && counts.emplace(event,std::array<int,2>{std::stoi(r.at(9)),std::stoi(r.at(10))}).second, "Bad paired event");
  }
  check(in.eof() && counts.size()==210, "Expected the first 210 events in both configurations");
  std::ofstream csv(out/"track_z_signed_5cm.csv");
  csv.exceptions(std::ios::badbit|std::ios::failbit);
  csv<<"arm,lo_cm,hi_cm,n_tracks,n_si\n";
  const int colors[]{TColor::GetColor("#7d0010"),TColor::GetColor("#006ca2")};
  for (int a=0;a<2;++a) {
    std::set<std::pair<int,unsigned>> seen;
    std::array<Sides,2> sides{};
    for(int c=0;c<2;++c) {
      auto &h=hist[a][c];
      h=std::make_unique<TH1D>(("signed_z_"+names[c]+"_"+arms[a]).c_str(),
                              ";Fitted track z at path length 0 (cm);Tracks per 5 cm",nbins,low,high);
      h->SetDirectory(nullptr); h->SetLineWidth(3); h->SetMarkerStyle(a?25:20); h->SetMarkerSize(1.05);
      h->SetLineColor(colors[a]); h->SetMarkerColor(colors[a]);
      h->GetXaxis()->SetTitleSize(.046); h->GetYaxis()->SetTitleSize(.046);
      h->GetXaxis()->SetLabelSize(.04); h->GetYaxis()->SetLabelSize(.04);
      h->GetXaxis()->SetTitleOffset(1.24); h->GetYaxis()->SetTitleOffset(1.27);
      h->GetXaxis()->SetNdivisions(512);
    }
    std::ifstream f(dir.parent_path()/arms[a]/"tracks.csv");
    check(bool(std::getline(f,line)), "No tracks.csv");
    auto h=fields(line);
    check(h.at(0)=="event" && h.at(1)=="rid" && h.at(4)=="z" && h.at(9)=="nMVTX" && h.at(10)=="nINTT","Track schema changed");
    while (std::getline(f,line)) {
      auto r=fields(line);
      check(r.size()==h.size(),"Malformed track row");
      const int ev=std::stoi(r[0]);
      if(!counts.count(ev))continue;
      check(seen.emplace(ev,std::stoul(r[1])).second,"Duplicate track ID within an event");
      check(--counts.at(ev)[a]>=0, "Too many tracks in event");
      const double z=std::stod(r[4]);
      check(std::isfinite(z) && z>=low && z<high, "Track outside signed-z histogram");
      const bool si=std::stoi(r[9])>=1 && std::stoi(r[10])>=1;
      check(!si || (z>=-30 && z<30),"Silicon track outside the plotted range");
      hist[a][0]->Fill(z); sides[0].add(z);
      if(si){hist[a][1]->Fill(z); sides[1].add(z);}
    }
    check(f.eof(), "Error reading tracks");
    for(const auto &n:counts)check(n.second[a]==0,"Incomplete track listing");
    for(int b=1;b<=nbins;++b) {
      csv<<arms[a]<<','<<low+(b-1)*step<<','<<low+b*step<<','
         <<hist[a][0]->GetBinContent(b)<<','<<hist[a][1]->GetBinContent(b)<<'\n';
    }
    for(int c=0;c<2;++c) {
      const auto &s=sides[c];
      check(hist[a][c]->Integral()==s.total() && hist[a][c]->GetEntries()==s.total(), "Bad integral");
      std::cout<<arms[a]<<" "<<names[c]<<" z<0 "<<s.negative<<" z=0 "<<s.zero<<" z>0 "<<s.positive<<" total "<<s.total()<<'\n';
    }
  }
  csv.close();
}
void draw(const fs::path& out,const Hists& h) {
  TCanvas cv("signed_track_z","",1800,840);
  cv.SetCanvasSize(1800,840);
  TLatex text;
  text.SetNDC();text.SetTextFont(62);text.SetTextSize(.042);
  text.DrawLatex(.035,.929,"Signed track z in matched Run 28 events");
  text.SetTextFont(42);text.SetTextSize(.028);
  text.DrawLatex(.035,.873,"PYTHIA Jet20   /   210 events per configuration   /   no jet cut or cross-section weight");
  const char* title[]={"All fitted tracks","At least one MVTX and one INTT cluster"};
  for(int c=0;c<2;++c){
    cv.cd();
    auto* pad=new TPad(("signed_panel_"+std::to_string(c)).c_str(),"",.004+.497*c,.095,.493+.497*c,.824);
    pad->SetLeftMargin(.144);pad->SetRightMargin(.044);pad->SetTopMargin(.17);pad->SetBottomMargin(.155);
    pad->SetTicks(1,1);pad->Draw();pad->cd();
    // Restrict only the display copies on the right. Both saved TH1s retain all 48 bins.
    auto* old=static_cast<TH1D*>(h[0][c]->DrawCopy("HIST","_draw"));
    if(c)old->GetXaxis()->SetRangeUser(-30.,30.);
    const double ymax=std::max(h[0][c]->GetMaximum(),h[1][c]->GetMaximum())*1.12;
    old->SetMinimum(0.);old->SetMaximum(ymax);
    auto* zero=new TLine(0.,0.,0.,ymax);
    zero->SetLineStyle(2);zero->SetLineWidth(2);zero->SetLineColor(kGray+1);zero->Draw();
    auto* now=static_cast<TH1D*>(h[1][c]->DrawCopy("HIST SAME","_draw"));
    if(c)now->GetXaxis()->SetRangeUser(-30.,30.);
    old->Draw("P SAME");now->Draw("P SAME");
    auto* legend=new TLegend(.135,.847,.964,.914);
    legend->SetNColumns(2);legend->SetFillStyle(0);legend->SetBorderSize(0);
    legend->SetTextSize(.032);legend->SetTextFont(42);
    for(int a=0;a<2;++a) {
      string label=(a?"New, streaming off":"Old, streaming on")+string("  (")+std::to_string(int(h[a][c]->GetEntries()))+")";
      legend->AddEntry(a?now:old,label.c_str(),"lp");
    }
    legend->Draw();
    text.SetTextFont(62);text.SetTextSize(.044);text.DrawLatex(.143,.948,title[c]);
    pad->Modified();pad->Update();
  }
  cv.cd();text.SetTextFont(42);text.SetTextSize(.025);
  text.DrawLatex(.035,.036,"Each track contributes once. The right panel shows all tracks passing both silicon cuts within a narrower range.");
  for (const char* ext:{".png",".pdf"})cv.Print((out/("track_z_signed"+string(ext))).c_str());
  TFile dest((out/"track_z_signed.root").c_str(),"CREATE");
  check(!dest.IsZombie(),"Cannot create ROOT output");
  for (const auto &arm:h)for(const auto &piece:arm)check(piece->Write()>0,"Histogram write failed");
  TNamed info("coordinate","SvtxTrack_v4::get_z() at path length zero in cm. Run 28 Jet20GeV segment 000000, events 1 to 210.");
  check(info.Write()>0 && cv.Write()>0,"ROOT metadata or canvas write failed");
  dest.Close();
}
void verify(const fs::path& out,const Hists& h){
  TFile f((out/"track_z_signed.root").c_str(),"READ");
  check(!f.IsZombie()&&!f.TestBit(TFile::kRecovered),"Invalid output file");
  check(f.Get<TCanvas>("signed_track_z")!=nullptr,"No signed z canvas");
  for (const auto &arm:h) for (const auto &piece:arm){
    const auto* saved=f.Get<TH1D>(piece->GetName());
    check(saved && saved->GetNbinsX()==nbins && saved->GetEntries()==piece->GetEntries(),"Track totals changed");
    for (int b=0;b<=nbins+1;++b)check(saved->GetBinContent(b)==piece->GetBinContent(b),"Signed z bin mismatch");
  }
}
}

int main(int argc,char**argv) try {
  if(argc!=3 && argc!=4)throw std::runtime_error("plot_track_z_signed REVIEW OUTPUT [--verify]");
  gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetTextFont(42);
  const fs::path dir=argv[1],out=argv[2];
  Hists h;
  read(dir,out,h);
  if(argc==3)draw(out,h);
  else check(string(argv[3])=="--verify","Unknown mode");
  verify(out,h);
  std::cout<<"Verified all signed track histograms and saved canvas.\n";
  return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

