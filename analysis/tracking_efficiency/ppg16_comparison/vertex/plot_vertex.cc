// Plot full Run 28 z, and independent x and y from the same G4 primary vertex.
// The PPG-16 references are marginal probabilities integrated over each bin.
#include <TFile.h>
#include <TH1D.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TCanvas.h>
#include <TLine.h>
#include <TLegend.h>
#include <TColor.h>
#include <TLatex.h>
#include <TF1.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <sstream>
#include <array>
#include <string>
#include <set>
#include <stdexcept>
using namespace std;
void check(bool b, string what){if(!b)throw runtime_error(what);}
double gauss(double x,double mu,double sig){return .5*erfc((mu-x)/(sqrt(2.)*sig));}
void text(double x,double y,const string& l,double s,int col,int font=42,int a=12){
 TLatex t;t.SetNDC();t.SetTextColor(col);t.SetTextSize(s);t.SetTextAlign(a);t.SetTextFont(font);t.DrawLatex(x,y,l.c_str());
}
int main()try{
 gROOT->SetBatch(true);gStyle->SetOptStat(0); TH1::AddDirectory(false);
 const array<string,6> names{"MB","Jet5","Jet8","Jet12","Jet20","PPG16"};
 const array<string,3> axes{"x","y","z"};
 const array<double,3> mu{-.0716,.1401,-.4175},sd{.012,.012,16.0};
 const double low[]={-.14,-.07,-400.},high[]={.07,.21,400.};
 const int nbin[]={42,56,200};
 const char* hex[]={"#0068AC","#DB6319","#00865C","#8958A6","#C2395A","#172436"};
 TH1D* h[6][3];TFile output("truth_pv.root","RECREATE");check(!output.IsZombie(),"output");
 ofstream stats("summary.csv"),series("density.csv");
 stats.exceptions(ios::badbit|ios::failbit);series.exceptions(ios::badbit|ios::failbit);
 stats<<setprecision(12)<<"sample,nXY,meanX,sdX,meanY,sdY,nZ,meanZ,sdZ,n10,n20,f10,f20\n";
 series<<setprecision(13)<<"axis,lo,hi,MB,Jet5,Jet8,Jet12,Jet20,PPG16\n";
 for(int s=0;s<6;s++){
  const string name=names[s],file=s>0?name+"GeV":name;
  for(int k=0;k<3;++k)h[s][k]=new TH1D((name+"_"+axes[k]).c_str(),"",nbin[k],low[k],high[k]);
  if(s==5){
   for(int k=0;k<3;k++){
    auto* v=h[s][k];
    for(int i=1;i<=v->GetNbinsX();i++){
     auto cdf=[&](double x){return gauss(x,mu[k],sd[k]);};
     v->SetBinContent(i,100*(cdf(v->GetBinLowEdge(i+1))-cdf(v->GetBinLowEdge(i))));
    }
   }
   auto win=[](double l){return gauss(l,-.4175,16.)-gauss(-l,-.4175,16.);};
   stats<<name<<",,-0.0716,0.012,0.1401,0.012,,-0.4175,16,,,"<<win(10)<<','<<win(20)<<'\n';
   continue;
  }
  ifstream xy("direct/"+file+".csv");string line;getline(xy,line);check(line=="sample,segment,event,x,y,z","xy header");
  set<pair<int,int>> ids;set<int> segments;
  double totals[2]{},second[2]{};
  while(getline(xy,line)){
   replace(line.begin(),line.end(),',',' ');istringstream row(line);
   int seg,ev;double x,y,z;string q;
   check(bool(row>>q>>seg>>ev>>x>>y>>z)&&q==file&&ids.emplace(seg,ev).second,"xy event");
   segments.insert(seg);h[s][0]->Fill(x);h[s][1]->Fill(y);
   totals[0]+=x;totals[1]+=y;second[0]+=x*x;second[1]+=y*y;
  }
  int n=ids.size();check(n==6000&&segments.size()==6,"sample size");
  stats<<name<<','<<n;
  for(int k=0;k<2;++k){
   auto mean=totals[k]/n;
   stats<<','<<mean<<','<<sqrt(second[k]/n-mean*mean);
   h[s][k]->Scale(100./n);
  }
  ifstream z("fullz/"+file+".z");string what;long long input,ok,n10,n20,uf,of;double mean,dev;
  z>>what>>input>>ok>>mean>>dev>>n10>>n20>>uf>>of;
  check(z.good()&&what==file&&input==ok&&input==(s?10000000:20000000),"z rows "+file);
  long long count=0,check10=0,check20=0;
  for(int j=0;j<402;++j){
   int bin;long long m;double center;
   check(bool(z>>bin>>center>>m)&&bin==j&&m>=0,"z bin");
   count+=m;if(abs(center)<10)check10+=m;if(abs(center)<20)check20+=m;
   h[s][2]->Fill(center,m*100./ok);
  }
  check(count==ok&&n10==check10&&n20==check20,"z integral");
  stats<<','<<ok<<','<<mean<<','<<dev<<','<<n10<<','<<n20<<','<<double(n10)/ok<<','<<double(n20)/ok<<'\n';
 }
 for(int k=0;k<3;k++){
  for(int i=1;i<=nbin[k];++i){
   series<<axes[k]<<','<<h[0][k]->GetBinLowEdge(i)<<','<<h[0][k]->GetBinLowEdge(i+1);
   for(int j=0;j<6;++j)series<<','<<h[j][k]->GetBinContent(i);
   series<<'\n';
  }
  for(int s=0;s<6;++s){
   auto* v=h[s][k];check(abs(v->Integral(0,nbin[k]+1)-100)<.0001,"normalization");
   v->SetLineColor(TColor::GetColor(hex[s]));v->SetLineWidth(s==5?4:2);v->SetLineStyle(s==5?7:1);
   if(s==5)v->Sumw2(false);
   for(int i=0;i<=nbin[k]+1;++i){
    double frac=v->GetBinContent(i)/100.;
    v->SetBinError(i,s==5?0:100*sqrt(frac*(1-frac)/(k<2?6000:s?1.e7:2.e7)));
   }
   v->GetXaxis()->SetTitle((axes[k]+" (cm)").c_str());
   v->GetYaxis()->SetTitle(k==2?"Events per 4 cm (%)":"Events per 0.005 cm (%)");
   v->Write();
  }
 }
 stats.close();series.close();
 int ink=TColor::GetColor("#182D40"),sub=TColor::GetColor("#3C5466");
 TCanvas c("pv","Truth primary vertices",1920,960);c.SetCanvasSize(1920,960);
 text(.031,.943,"Truth primary vertices in Run 28 and the PPG-16 Gaussian model",.045,ink,62);
 text(.971,.943,"sPHENIX Internal",.024,sub,42,32);
 text(.031,.885,"Run 28 MC uses a 0 mrad crossing angle. Run 3 p+p data and the PPG-16 simulation use 1.5 mrad.",.029,sub);
 TLegend leg(.027,.762,.965,.84);leg.SetNColumns(6);leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextFont(42);leg.SetTextSize(.028);
 for(int j=0;j<6;j++)leg.AddEntry(h[j][0],j==5?"PPG-16":names[j].c_str(),"l");
 leg.Draw();
 for(int k=0;k<3;k++){
  c.cd();auto pad=new TPad(("panel"+axes[k]).c_str(),"",.002+k*.331,.19,.332+k*.331,.755);
  pad->SetLeftMargin(.145);pad->SetRightMargin(.045);pad->SetTopMargin(.055);pad->SetBottomMargin(.17);pad->Draw();pad->cd();
  const double xmin[]={-.14,-.07,-280.},xmax[]={.07,.21,280.};const double ymax[]={21,21,11};
  auto frame=pad->DrawFrame(xmin[k],0,xmax[k],ymax[k]);
  for(auto ax:{frame->GetXaxis(),frame->GetYaxis()}){ax->SetTitleFont(42);ax->SetLabelFont(42);ax->SetTitleSize(.047);ax->SetLabelSize(.043);ax->SetNdivisions(505);ax->SetTitleColor(ink);ax->SetLabelColor(sub);}
  frame->GetXaxis()->SetTitle(h[0][k]->GetXaxis()->GetTitle());frame->GetYaxis()->SetTitle(h[0][k]->GetYaxis()->GetTitle());
  frame->GetXaxis()->SetTitleOffset(1.13);frame->GetYaxis()->SetTitleOffset(1.38);
  for(int j=0;j<6;j++)h[j][k]->Draw("HIST SAME");
  pad->RedrawAxis();
 }
 c.cd();
 text(.034,.162,"Run 28 samples overlap. About 24% of events have |z| < 20 cm, compared with 79% for the PPG-16 Gaussian.",.029,ink,62);
 text(.034,.099,"Each sample has unit area. The x and y panels use 6,000 G4 primary vertices per sample. The z panel uses all 60 million events.",.024,sub);
 text(.034,.051,"PPG-16 note, Sec. 4.1, lines 161-165. Gaussian means in cm are (-0.0716, 0.1401, -0.4175), with widths (0.012, 0.012, 16).",.023,sub);
 c.Write();c.SaveAs("truth_pv.png");c.SaveAs("truth_pv.pdf");output.Close();
 return 0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}
