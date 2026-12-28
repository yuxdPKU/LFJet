#include "../style/MC29Style.h"
// Full, pre-slice, leading truth jet spectrum for the 4 Run 29 samples.
// The input is read and validated by assemble.py before this program is called.
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TGraph.h>
#include <TLine.h>
#include <TNamed.h>
#include <TStyle.h>
#include <TColor.h>
#include <TLatex.h>
#include <TROOT.h>
#include <algorithm>
#include <string>
#include <sstream>
#include <fstream>
#include <cmath>
#include <array>
#include <vector>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace std;
namespace {
constexpr int nb=1000;
constexpr double xmax=100.,binwidth=xmax/nb;
void check(bool v,string msg){if(!v)throw runtime_error(msg);}
struct Data{
 string sample; int nfiles=0,nempty=0; long double lumi=0;double maximum=0.;
 array<long long,nb> hist{};
 long long events()const{return nfiles*1000LL;}
 double weight()const{return 1./lumi;}
 long long range(int lo,int hi)const{long long c=0;for(int k=lo*10;k<hi*10;k++)c+=hist[k];return c;}
};
void read_block(Data& d,const string& input){
 ifstream f(input);string line;int count=0;
 while(getline(f,line)){
  string s;int id,n,nojet;double lum,xsec,mx;istringstream in(line);
  check(bool(in>>s>>id>>n>>lum>>xsec>>nojet>>mx)&&s==d.sample&&id==d.nfiles&&n==1000&&abs(xsec*lum-1000)<1e-4,"bad key or exposure "+input);
  check(mx<xmax,"Extend the upper display range to include all generated leading jets");
  d.lumi+=lum;d.maximum=max(d.maximum,mx);d.nempty+=nojet;
  int v,k,total=0,prev=-1;char colon;
  while(in>>k>>colon>>v){
   check(k>=0&&k<nb&&k>prev&&colon==':'&&v>0,"invalid histogram");
   d.hist[k]+=v;total+=v;prev=k;
  }
  check(total==1000&&in.eof(),"wrong bin totals");
  ++d.nfiles;++count;
 }
 check(count==50,"invalid block");
}
void label(double x,double y,const string &s,double size,int color,int font=42,int align=12){
 TLatex t;t.SetNDC();t.SetTextAlign(align);t.SetTextSize(size);t.SetTextFont(font);t.SetTextColor(color);t.DrawLatex(x,y,s.c_str());
}
void steps(TH1D* h){
 // A zero bin has no finite log ordinate. Interrupt the outline across it
 // instead of drawing a spurious vertical line down to an arbitrary floor.
 vector<double>x,y;
 auto flush=[&](){if(x.empty())return;
  auto g=new TGraph(x.size(),x.data(),y.data());g->SetLineWidth(3);g->SetLineColor(h->GetLineColor());g->SetFillStyle(0);g->Draw("L SAME");
  x.clear();y.clear();};
 for(int i=1;i<=nb;i++){
  const double v=h->GetBinContent(i);
  if(v>0){x.push_back(h->GetBinLowEdge(i));x.push_back(h->GetBinLowEdge(i+1));y.push_back(v);y.push_back(v);}
  else flush();
 }
 flush();
}
}
int main(int argc,char**argv)try{
 check(argc==3,"overlay /path/to/manifest.list nsegments");
 int n=stoi(argv[2]);check(n>0&&n<=10000&&n%50==0,"incorrect coverage");
 lfmcplot::init();TH1::AddDirectory(false);
 array<Data,4> data;array<string,4> names={"MB","Jet10GeV","Jet12GeV","Jet20GeV"};
 array<string,4> legend={"MB","Jet10","Jet12","Jet20"};
 const int boundaries[]={0,10,14,21,32};const char* colors[]={"#075CB4","#07825D","#E07A00","#BC163C"};
 ifstream list(argv[1]);string path;
 for(int i=0;i<4;i++){
  auto& d=data[i];d.sample=names[i];
  for(int j=0;j<n/50;j++){check(bool(getline(list,path)),"truncated list");read_block(d,path);}
  check(d.nfiles==n,"coverage");
 }
 check(!getline(list,path),"extra inputs");
 ofstream csv("spectrum.csv"),stats("sample_counts.csv");
 for(auto f:{&csv,&stats})f->exceptions(ios::badbit|ios::failbit);
 csv<<setprecision(16)<<"sample,low_GeVc,high_GeVc,events,weighted_pb,dsigma_dpT_pb_per_GeVc,dsigma_dpT_se_pb_per_GeVc\n";
 stats<<setprecision(16)<<"sample,n,empty,max_jet_pT,luminosity_pb_inverse,sigma_pb,weight_pb,leading_0_10,leading_10_14,leading_14_21,leading_21_32,leading_32_inf,proposed_in_slice\n";
 TFile output("leading_truth_overlay.root","RECREATE");check(!output.IsZombie(),"unable to write");
 TH1D *spec[4];
 for(int i=0;i<4;i++){
  auto& d=data[i];
  auto *h=new TH1D(("dsigma_"+d.sample).c_str(),";Leading truth jet p_{T} [GeV];d#sigma/dp_{T} [pb/GeV]",nb,0,xmax);spec[i]=h;
  TH1D raw(("events_"+d.sample).c_str(),";Leading truth jet p_{T} [GeV];Events",nb,0,xmax);
  h->SetLineWidth(3);h->SetLineColor(TColor::GetColor(colors[i]));h->SetFillStyle(0);
  raw.SetFillStyle(0);raw.SetLineColor(h->GetLineColor());raw.SetLineWidth(3);
  // In the plotted shape, unassigned events have no leading pT.
  // They stay in the generated exposure and LFJet's MB bin audit.
  for(int j=0;j<nb;j++){
   const auto c=d.hist[j]-(j==0?d.nempty:0);check(c>=0,"bad missing jet count");
   raw.SetBinContent(j+1,c);raw.SetBinError(j+1,sqrt(c));
   h->SetBinContent(j+1,c*d.weight()/binwidth);h->SetBinError(j+1,sqrt(c)*d.weight()/binwidth);
   csv<<d.sample<<','<<j/10.<<','<<(j+1)/10.<<','<<c<<','<<c*d.weight()<<','<<h->GetBinContent(j+1)<<','<<h->GetBinError(j+1)<<'\n';
  }
  raw.SetEntries(d.events()-d.nempty);h->SetEntries(raw.GetEntries());raw.Write();h->Write();
  check(raw.Integral()+d.nempty==d.events(),"integral");
  check(abs(h->Integral("width")*d.lumi+d.nempty-d.events())<.01,"normalization");
  stats<<d.sample<<','<<d.events()<<','<<d.nempty<<','<<d.maximum<<','<<double(d.lumi)<<','<<d.events()*d.weight()<<','<<d.weight();
  for(int r=0;r<4;r++)stats<<','<<d.range(boundaries[r],boundaries[r+1]);
  stats<<','<<d.range(32,100)<<','<<d.range(boundaries[i],boundaries[i+1])<<'\n';
 }
 csv.close();stats.close();
 const int ink=TColor::GetColor("#17293D"),grey=TColor::GetColor("#596476"),linec=TColor::GetColor("#8A929E");
 TCanvas c("c_run29","Run 29",1900,1100);c.SetCanvasSize(1900,1100);
 c.SetLogy(); c.SetTickx(1);c.SetTicky(1);
 c.SetLeftMargin(.129);c.SetRightMargin(.032);c.SetBottomMargin(.145);c.SetTopMargin(.059);
 auto *frame=c.DrawFrame(0,0.01,xmax,2e12);
 frame->GetXaxis()->SetTitle("Leading truth jet p_{T} [GeV]");
 frame->GetYaxis()->SetTitle("d#sigma/dp_{T}  [pb/GeV]");
 frame->GetYaxis()->SetTitleOffset(1.25);frame->GetXaxis()->SetTitleOffset(1.09);
 for(auto *a:{frame->GetXaxis(),frame->GetYaxis()}){
  a->SetLabelColor(ink);a->SetTitleColor(ink);a->SetLabelSize(.032);a->SetTitleSize(.039);
  a->SetLabelFont(42);a->SetTitleFont(42);a->SetLabelOffset(.009);
 }
 frame->GetXaxis()->SetNdivisions(510);
 for(int i=1;i<=4;i++){
  auto *q=new TLine(boundaries[i],.01,boundaries[i],2e12);
  q->SetLineColor(linec);q->SetLineStyle(7);q->SetLineWidth(2);q->Draw();
  label(.129+.839*boundaries[i]/xmax,.964,to_string(boundaries[i]),.028,grey,62,22);
 }
 for(auto*h:spec)steps(h);
 c.RedrawAxis();
 TLegend key(.493,.643,.945,.720);key.SetBorderSize(0);key.SetFillStyle(0);key.SetTextSize(.034);key.SetNColumns(4);key.SetTextFont(42);
 for(int k=0;k<4;k++)key.AddEntry(spec[k],legend[k].c_str(),"l");
 key.Draw();
 lfmcplot::mark(.50,.881,.043);
 label(.50,.759,"Run 29, PYTHIA 8, R = 0.4, |#eta_{jet}| #leq 0.7",.032,kBlack);
 label(.50,.610,"Before stitching, 0.1 GeV bins",.030,kBlack);
 label(.50,.557,"Dashed lines mark proposed boundaries",.029,kBlack);
 lfmcplot::finish(c);
 TNamed("Definition","Leading R=0.4 jet among stored jets with |eta| <= 0.7. No jet pT cut. Empty collections counted in exposure only. All overlapping samples shown separately.").Write();
 c.Write();c.SaveAs("leading_truth_overlay.png");c.SaveAs("leading_truth_overlay.pdf");output.Close();
 return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}