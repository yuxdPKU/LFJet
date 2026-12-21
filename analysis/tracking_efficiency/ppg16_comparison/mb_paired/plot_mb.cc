// MB-only streaming test. The truth denominator and every input segment are paired.
// Ratios are counts, so the common event weight cancels. A zero denominator is blank.
#include <TCanvas.h>
#include <TPad.h>
#include <TH1F.h>
#include <TGraphErrors.h>
#include <TFile.h>
#include <TROOT.h>
#include <TMarker.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TLine.h>
#include <TColor.h>
#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <string>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Key=tuple<string,string,int,string>;
struct Count { double lo,hi,t,a,m,si; };
struct Ref { double lo,hi,y,dy; };
vector<string> split(string line) {
 vector<string> fields;
 istringstream in(line); string part;
 while(getline(in,part,','))fields.push_back(part);
 return fields;
}
void require(bool ok,const string& msg) { if(!ok)throw runtime_error(msg); }
void label(double x,double y,string title,double sz,int c,int font=42,int align=12) {
 TLatex t;t.SetTextSize(sz);t.SetTextAlign(align);t.SetNDC();t.SetTextFont(font);t.SetTextColor(c);t.DrawLatex(x,y,title.c_str());
}
string number(double v) { ostringstream a; a<<setprecision(10)<<v;return a.str(); }
void add(TGraphErrors& g,double lo,double hi,double y,double dy) {
 int n=g.GetN();g.SetPoint(n,(lo+hi)/2,100*y);g.SetPointError(n,(hi-lo)/2,100*dy);
}
int main(int argc,char**argv)try{
 require(argc==4,"plot_mb COUNTS_CSV TABLE3_CSV N_SEGMENTS");
 gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetEndErrorSize(1.5);
 ifstream in(argv[1]),ref(argv[2]);string line;
 require(in&&ref,"Cannot open inputs");
 map<Key,Count> counts;map<pair<int,int>,Ref> table;
 bool paired=false;
 getline(in,line);require(line.rfind("region,species,pvz,bin,low,high,arm,T,A,Pair,M,anySi,",0)==0,"counts header");
 while(getline(in,line)) {
  auto f=split(line);require(f.size()>=18,"counts row");
  if(f[0]!="inclusive"&&f[0]!="PPG_Overleaf")continue;
  require(f[6]=="old"||f[6]=="new","arm"); paired|=f[6]=="new";
  if(f[2]!="all" && f[2]!="absz_lt20")continue;
  Count v{stod(f[4]),stod(f[5]),stod(f[7]),stod(f[8]),stod(f[10]),stod(f[11])};
  require(v.t>=v.a && v.a>=v.m && v.m>=0 && v.si>=0 && v.si<=v.t,"nested counts");
  require(counts.emplace(Key(f[0]+f[2],f[1],stoi(f[3]),f[6]),v).second,"duplicate");
 }
 getline(ref,line);
 while(getline(ref,line)) {
  auto f=split(line);if(f.at(0)!="Overleaf_20261019")continue;
  for(int s=0;s<2;++s) {
   Ref v{stod(f[2]),stod(f[3]),stod(f[4+s*2]),stod(f[5+s*2])};
   require(table.emplace(make_pair(s,stoi(f[1])),v).second,"duplicate reference");
  }
 }
 require(table.size()==32,"incomplete Table 3");
 const int nseg=stoi(argv[3]);require(nseg>0&&nseg<=10000,"wrong exposure");
 const string status=(paired?(nseg==10000?"Paired sample":"Partial sample"):"Original sample only");
 auto fmt=[](int n){string s=to_string(n);for(int i=int(s.size())-3;i>0;i-=3)s.insert(i,",");return s;};
 const string exposure=status+"   /   "+fmt(nseg)+" MB segments   /   "+fmt(nseg*1000)+" events";
 int ink=TColor::GetColor("#173044"),sub=TColor::GetColor("#415C70"),grid=TColor::GetColor("#DFE6EA");
 int c[3]={TColor::GetColor("#1565A5"),TColor::GetColor("#CB4527"),ink},sym[3]={24,20,22};
 const char* legend[3]={"Streaming on","Streaming off","PPG-16 Table 3"};
 const string species[]={"Kshort","Lambda","LambdaBar","LambdaBoth"};
 const char* titles[]={"K^{0}_{S}","#Lambda","#bar{#Lambda}","#Lambda + #bar{#Lambda}"};
 const char* axes[]={"A / T (%)","M / A (%)","M / T (%)","Pair with Si / T (%)"};
 ofstream delta("ppg16_difference.csv");
 delta.exceptions(ios::failbit|ios::badbit);
 delta<<"species,pvz,low,high,arm,T,pair_with_Si,eff,PPG16,PPG16_err,difference_pp\n";
 TFile out("mb_efficiencies.root","RECREATE");require(!out.IsZombie(),"ROOT output");
 for(int view=0;view<2;view++){
  int nx=view?2:3,ny=view?2:3;
  string stem=view?"ppg16_comparison":"mb_efficiencies";
  TCanvas cv(stem.c_str(),"",1620,view?1130:1350);cv.SetCanvasSize(1620,view?1130:1350);
  label(.04,.96,view?"Two tracks with silicon hits":"Inclusive tracking efficiency",.036,ink,62);
  label(.958,.961,"sPHENIX Internal",.022,sub,42,32);
  label(.04,.91,exposure,.0215,sub);
  for(int k=0;k<3;k++){
   if(k==1&&!paired)continue;
   double x=.049+.22*k;
   TMarker m(x,.868,(!view&&k==2)?33:sym[k]);m.SetNDC();m.SetMarkerSize(1.6);m.SetMarkerColor(c[k]);m.DrawClone();
   label(x+.016,.868,(!view&&k==2)?"Truth acceptance":legend[k],.021,c[k],62);
  }
  for(int ix=0;ix<nx;ix++)for(int iy=0;iy<ny;iy++){
   const int sp=view&&ix==1?3:ix;
   const string z=(view&&iy==1)?"absz_lt20":"all",region=(view?"PPG_Overleaf":"inclusive")+z;
   TGraphErrors g[3];double ymax=0;
   for(int i=0;i<(view?16:8);i++){
    Count a=counts.at(Key(region,species[sp],i,"old"));
    Ref r{};
    if(view){
     r=table.at({ix,i});require(abs(a.lo-r.lo)<1e-6&&abs(a.hi-r.hi)<1e-6,"incompatible reference bin");
     add(g[2],r.lo,r.hi,r.y,r.dy);ymax=max(ymax,r.y+r.dy);
    }
    for(int k=0;k<=int(paired);k++){
     string arm=k?"new":"old";Count b=counts.at(Key(region,species[sp],i,arm));
     require(a.t==b.t&&a.a==b.a&&a.lo==b.lo&&a.hi==b.hi,"truth changed");
     if(!view&&iy==0&&k==0&&paired)continue; // Acceptance is identical by construction.
     double num=view?b.si:iy==0?b.a:b.m,den=!view&&iy==1?b.a:b.t;
     double y=den?num/den:0;
     if(view)delta<<species[sp]<<','<<z<<','<<b.lo<<','<<b.hi<<','<<arm<<','<<b.t<<','<<b.si<<','<<(den?number(y):"")<<','<<r.y<<','<<r.dy<<','<<(den?number(100*(y-r.y)):"")<<'\n';
     if(!den)continue;
     double err=sqrt(y*(1-y)/den);
     add(g[k],b.lo,b.hi,y,err);ymax=max(ymax,y+err);
    }
   }
   cv.cd();double h=.74/ny,x=.012+.977*ix/nx,top=.842-h*iy;
   auto pad=new TPad(Form("p%d_%d_%d",view,ix,iy),"",x,top-h,x+.977/nx,top);
   pad->SetTopMargin(.14);pad->SetLeftMargin(.155);pad->SetBottomMargin(.184);pad->SetRightMargin(.055);pad->Draw();pad->cd();
   const double xmax=view?4.06:5.09;
   double ytop=(!view&&!iy)?105.:min(105.,max(view?25.:30.,ceil(115*ymax/5)*5));
   auto h0=pad->DrawFrame(.42,0,xmax,ytop);
   h0->GetYaxis()->SetTitle(axes[view?3:iy]);h0->GetXaxis()->SetTitle("Mother p_{T} (GeV/#it{c})");
   for(auto a:{h0->GetXaxis(),h0->GetYaxis()}){a->SetTitleFont(42);a->SetLabelFont(42);a->SetTitleSize(.052);a->SetLabelSize(.047);a->SetLabelColor(sub);a->SetTitleColor(ink);a->SetNdivisions(506);}
   h0->GetYaxis()->SetTitleOffset(view?1.:1.18);h0->GetXaxis()->SetTitleOffset(1.15);
   label(.55,.934,titles[sp]+string(view?(iy==0?"   /   all vertices":"   /   |z_{PV}^{truth}| < 20 cm"):""),.057,ink,62,22);
   for(int j=ytop>70?20:ytop>30?10:5;j<ytop;j+=ytop>70?20:ytop>30?10:5){
    TLine line(.42,j,xmax,j);line.SetLineColor(grid);line.DrawClone();
   }
   for(int k:{2,0,1}){
    if(!g[k].GetN())continue;
    int color=!view&&!iy?ink:c[k];
    g[k].SetName(Form("%s_%s_%d_%d",region.c_str(),species[sp].c_str(),iy,k));
    g[k].SetMarkerStyle(!view&&!iy?33:sym[k]);g[k].SetMarkerSize(1.28);g[k].SetLineWidth(2);g[k].SetMarkerColor(color);g[k].SetLineColor(color);g[k].DrawClone("P SAME");g[k].Write();
   }
   pad->RedrawAxis();
  }
  cv.cd();
  label(.04,.069,view?"Primary sample, |y| < 1. Each track has a silicon hit. The PPG-16 reference is unchanged between rows.":"A / T uses both truth daughters within |#eta| < 1.1. It is common to both configurations. M requires two distinct matched tracks.",.019,sub);
  label(.04,.033,view?"PPG-16 note, 19 Oct 2026, Table 3. The #Lambda^{0} reference is shown with both Run 28 charges. Reconstructed p_{T} and KF cuts differ.":"Both match weights must exceed 15. No silicon or BC cut is applied to M. Bins with no denominator are omitted.",.018,sub);
  cv.Write();cv.SaveAs((stem+".png").c_str());cv.SaveAs((stem+".pdf").c_str());
 }
 out.Close();delta.close();cout<<"Plotted "<<exposure<<endl;
 return 0;
}catch(const exception& x){cerr<<x.what()<<endl;return 1;}


