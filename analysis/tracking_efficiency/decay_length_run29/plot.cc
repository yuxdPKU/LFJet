#include "../../style/MC29Style.h"
// Plot the binned event-level counts and the Polyseed replay. ROOT 6 and C++17.
#include <TCanvas.h>
#include <TGaxis.h>
#include <TFile.h>
#include <TColor.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TGraphAsymmErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TH1.h>
#include <cmath>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
using Row=map<string,double>;
using Series=vector<Row>;
using Groups=map<string,Series>;
Groups F,P,G,O;
vector<string> fields(string line){
 vector<string> x;string a;istringstream in(line);while(getline(in,a,','))x.push_back(a);return x;
}
void read(Groups& m,const string& file,bool axis){
 ifstream f(file);string l;if(!getline(f,l))throw runtime_error(file);
 auto cols=fields(l);
 while(getline(f,l)){
  auto a=fields(l);Row v;for(size_t i=1+int(axis);i<a.size();i++)if(a[i].size())v[cols[i]]=stod(a[i]);
  m[a[0]+(axis?"/"+a[1]:"")].push_back(v);
 }
}
const string id[4]={"Kshort","Lambda","LambdaBar","LambdaSum"};
const string title[4]={"K_{S}^{0}","#Lambda","#bar{#Lambda}","#Lambda + #bar{#Lambda}"};
const string pt="Truth #it{p}_{T}(V^{0})  [GeV]";
int primary,light,col[7];TFile* file;string pdf,target;int page=0;
TCanvas *cv;
void label(double x,double y,const string& v,double size,int c,int font=42,int align=12){
 TLatex t;t.SetNDC();t.SetTextAlign(align);t.SetTextSize(size);t.SetTextFont(42);t.SetTextColor(c);t.DrawLatex(x,y,v.c_str());
}
void start(const string& name,const string& sub){
 cv->cd();cv->Clear();++page;
 label(.03,.965,"#it{#bf{sPHENIX}} Simulation Internal",.029,kBlack);label(.03,.917,page==8 ? "p+p, #sqrt{s} = 200 GeV   /   PPG-16 MC" : "p+p, #sqrt{s} = 200 GeV   /   Run 29, MB",.024,kBlack);label(.97,.944,name,.031,kBlack,42,32);
 label(.031,.883,sub,.024,primary);
}
void end(const string& s,const string& f,string tag){
 cv->cd();label(.031,.097,s,.024,primary,62);label(.031,.043,f,.019,light);
 lfmcplot::finish(*cv);cv->Print(pdf.c_str(),("Title:"+tag).c_str());cv->Print((target+"/"+tag+".png").c_str());
}
int panelid;
TH1 *frame=nullptr;
void panel(int i,string t,string x,string y,double xmin,double xmax,double ymax,double ymin=0,bool log=false){
 panelid=i;cv->cd();double l=.017+.492*(i%2),b=.507-.358*(i/2);
 auto*p=new TPad(Form("p%d_%d",page,i),"",l,b,l+.475,b+.348);
 p->SetLeftMargin(.135);p->SetRightMargin(.036);p->SetTopMargin(.17);p->SetBottomMargin(.192);p->SetGridy(0);p->SetTicks(1,1);p->SetLogy(log);p->Draw();p->cd();
 auto*h=p->DrawFrame(xmin,ymin,xmax,ymax); frame=h;
 auto*ax=h->GetXaxis();auto*ay=h->GetYaxis();
 ax->SetTitle(x.c_str());ay->SetTitle(y.c_str());ax->SetNdivisions(508);if(!log)ay->SetNdivisions(505);
 for(auto*a:{ax,ay}){a->SetTitleSize(.058);a->SetLabelSize(.051);a->SetLabelColor(primary);a->SetTitleColor(primary);a->SetTitleFont(42);}
 ax->SetTitleOffset(1.37);ay->SetTitleOffset(1.05);
 label(.136,.925,t,.063,primary,62);
}
void vert(double x,double y,int color){TLine g;g.SetLineColor(color);g.SetLineStyle(7);g.SetLineWidth(2);g.DrawLine(x,0,x,y);}
void layers(double top,bool zoom){
 for(double r:{2.523,3.336,4.148})vert(r,top,col[4]);
 if(!zoom)for(double r:{7.1844,7.7284,9.6764,10.2584})vert(r,top,col[5]);
}
struct Spec{Series *d;string key,name;int color;};
void draw(vector<Spec> lines,double xlimit=1e4){
 double start=lines.size()==3?.553:.545;if(lines.size()==1)start=.6;
 auto *l=new TLegend(start,.855,.98,.993);l->SetBorderSize(0);l->SetFillStyle(0);l->SetTextSize(.049);l->SetTextFont(42);l->SetNColumns(int(lines.size()));
 for(auto &v:lines){
  auto*g=new TGraphAsymmErrors;g->SetName(Form("page%02d_%d_%s_%d",page,panelid,v.key.c_str(),v.color));g->SetTitle(v.name.c_str());
  for(auto&r:*v.d){
   if(!r.count("high")||!r.count(v.key))continue;
   double x=.5*(r.at("low")+r.at("high"));if(x>xlimit)continue;
   double y=r.at(v.key),a=0,b=0;
   if(v.key.rfind("density",0)==0){
    if(y<=0)continue;
    a=b=r.at("error"+v.key.substr(7));
   }else if(v.key=="ppgref"){a=b=r.at("sigma");}else{a=y-r.at(v.key+"_lo");b=r.at(v.key+"_hi")-y;}
   // Keep the original frame where possible. Include endpoints of all displayed errors.
   if(y+b>frame->GetMaximum())frame->SetMaximum(1.06*(y+b));
   if(gPad->GetLogy() && y-a>0 && y-a<frame->GetMinimum())frame->SetMinimum(.90*(y-a));
   int n=g->GetN();g->SetPoint(n,x,y);g->SetPointError(n,0,0,max(a,0.),max(b,0.));
  }
  int c=col[v.color];
  g->SetLineColor(c);g->SetMarkerColor(c);g->SetLineWidth(2);
  g->SetMarkerStyle(array<int,7>{20,21,26,24,25,22,23}.at(v.color));g->SetMarkerSize(1.1);
  g->Draw("LP SAME");l->AddEntry(g,v.name.c_str(),"lp");file->cd();g->Write();
 }
 l->Draw();
}
vector<Spec> species(Groups& groups,string axis,string key){
 vector<Spec> lines;
 for(int k:{0,1,2}) lines.push_back({&groups.at(id[k]+"/"+axis),key,title[k],k});return lines;
}
int main(int argc,char**argv)try{
 if(argc!=3)return 1;
 string src=argv[1];target=argv[2];
 read(F,src+"/flight.csv",true);
 for(const string &h:{id[0],id[1]}){double s=0,m=0;for(auto&r:F.at(h+"/R")){s+=r.at("S");m+=r.at("M");}
 for(auto&r:F.at(h+"/R"))if(r.count("densityS")){r["densityS"]*=s/m;r["errorS"]*=s/m;}}read(P,src+"/momentum.csv",true);read(G,src+"/polyseed.csv",false);read(O,src+"/slide6.csv",false);
 for(auto&[s,seq]:O)for(auto&r:seq)r["ppgref"]=r.at("ppg");
 lfmcplot::init();gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetGridColor(TColor::GetColor("#c9d5de"));gStyle->SetEndErrorSize(0);gStyle->SetLineScalePS(1.6);
 primary=TColor::GetColor("#162d42");light=TColor::GetColor("#415769");
 const char* pal[]={"#145eaa","#a3062d","#007c65","#27394b","#9169b0","#cb7d22","#457484"};
 for(int i=0;i<7;i++)col[i]=TColor::GetColor(pal[i]);
 pdf=target+"/silicon.pdf";
 file=new TFile((target+"/silicon.root").c_str(),"RECREATE");
 cv=new TCanvas("cv","",1750,1150);cv->SetCanvasSize(1750,1150);cv->Print((pdf+"[").c_str());
 const string bands="10 million MB events. T counts primary V^{0} with |z_{prod}| #leq 10 cm, 0.5 < p_{T}^{V^{0}} < 5 GeV. Only A adds |#eta_{V^{0}}| < 1.1. No daughter #eta or jet cut.";
 const string rtitle="Decay radius from detector axis  [cm]";
 const string l3="3D flight distance L  [cm]",lxy="Transverse flight distance L_{xy}  [cm]";
 start("Truth decay lengths and silicon efficiency","The top panels show flight distances for T at all mother #eta. S/M is conditional on two matched tracks in the mother acceptance.");
 for(int i:{0,1}){
  string a=i?"Lxy":"L3D",x=i?lxy:l3;
  panel(i,i?"Transverse displacement":"3D displacement",x,"Fraction / cm",0,50,.36,.00001,true);
  draw(species(F,a,"densityT"));
  panel(i+2,i?"Silicon vs. L_{xy}":"Silicon vs. L",x,"S / M",0,12,.96);
  draw(species(F,a,"S_M"),12.);
 }
 end("M requires two distinct tracks in A with weight > 15 each. S also requires MVTX and INTT on both tracks.",bands,"01_lengths");
 start("Where silicon matching falls","All pairs here are in A. The detector radius R = #sqrt{x_{decay}^{2} + y_{decay}^{2}} can differ from the displacement L_{xy} from the primary vertex.");
 for(int i:{0,1}){
  bool zoom=i==1;
  panel(i,zoom?"MVTX region":"Silicon layers",rtitle,"S / M",0,zoom?5:12,.91);
  layers(.91,zoom);draw(species(F,"R","S_M"),zoom?5:12);
 }
 for(int j:{0,1}){
  panel(j+2,title[j]+"  matched pairs",rtitle,"Fraction of M / cm",0,12,.29);
  layers(.29,false);auto*a=&F.at(id[j]+"/R");
  draw({{a,"densityM","All pairs",3},{a,"densityS","With silicon",j}},12.);
 }
 end("Dashed lines show the three MVTX radii (purple) and four INTT sensor radii (orange).",bands,"02_radius");
 start("How many MVTX clusters do matched pairs carry?","V counts pairs with MVTX on both tracks. The upper panels compare two different cluster thresholds.");
 for(int j:{0,1}){
  auto*d=&F.at(id[j]+"/R");
  panel(j,title[j]+"  MVTX on each track",rtitle,"Fraction of M",0,5,1.04);
  layers(1.04,true);draw({{d,"V_M","#geq 1 each",0},{d,"three_M","#geq 3 each",1}},5);
  panel(2+j,title[j]+"  two silicon detectors",rtitle,"Fraction of M",0,5,1.04);
  layers(1.04,true);draw({{d,"V_M","MVTX",0},{d,"S_M","MVTX + INTT",2}},5);
 }
 end("Both curves use M as the denominator. S requires an MVTX and an INTT cluster on each track.",bands,"03_clusters");
 start("Acceptance and tracking versus mother momentum","T includes all truth mother #eta. A applies |#eta_{V^{0}}| < 1.1. M requires a distinct associated track for each daughter in A.");
 {
  const string titles[]={"Mother acceptance","Tracking within acceptance","Silicon given a track pair","Silicon yield per truth mother"};
  const string keys[]={"A_T","M_A","S_M","S_T"},ys[]={"A / T","M / A","S / M","S / T"};
  for(int j=0;j<4;j++){
   panel(j,titles[j],pt,ys[j],.5,5,j==2?.61:j==3?.21:1.06);
   draw(species(P,"pt",keys[j]));
  }
 }
 end("S requires MVTX and INTT on both tracks. S/T excludes the final KFParticle selection and differs from F/T.",bands,"04_pt");
 start("Silicon efficiency within the mother acceptance","Only mothers with |#eta_{V^{0}}| < 1.1 enter these bins. Early decays have R < 2.523 cm.");
 {
  const string titles[]={"All matched pairs","Early decays among pairs","Silicon for early decays","Tracking within acceptance"};
  const string keys[]={"S_M","inner","pass","M_A"},ys[]={"S / M","M_{early} / M","S_{early} / M_{early}","M / A"};
  for(int j=0;j<4;j++){
   panel(j,titles[j],"Truth #eta(V^{0})",ys[j],-1.1,1.1,j==0?.61:1.06);
   draw(species(P,"eta",keys[j]));
  }
 }
 end("Early-decay silicon efficiencies require both tracks and a decay before the first nominal MVTX layer.",bands,"05_eta");
 start("Pair tracking and the PPG-16 comparison","The Table 3 reference uses a mother rapidity cut. Its track pair alone has no silicon requirement.");
 for(int j=0;j<2;j++){
   auto*q=&O.at(id[j]);
   for(auto&r:*q)r["ppgref"]=r.at("ppg");
   panel(j,title[j]+"  Table 3 cuts",pt,"Efficiency",.5,4,1.06);
   draw({{q,"ref_M_T","Pair / T",3},{q,"ref_anySi_T","Silicon / T",1}});
   panel(j+2,title[j]+"  joint efficiency",pt,"Efficiency",.5,4,.225);
   draw({{q,"ppgref","PPG-16 Table 3",3},{q,"ref_anySi_T","Run 29",1}});
 }
 end("The reference uses |y_{V^{0}}| < 1, no mother #eta cut and no production-z cut.","October 19 note, Section 4.1 and Table 3. All panels use the same truth p_{T} bins. Run 29 MB requires weight > 15 on both distinct tracks. No daughter p_{T} or #eta cut.","06_note");
 start("Polyseed with a common pair definition","Count each primary mother once in its truth bin. Each daughter needs a distinct track with weight > 15, an MVTX cluster and a common valid crossing.");
 for(int j=0;j<4;j++){
  const int k=vector<int>{0,3,1,2}[j];auto*q=&G.at(id[k]);
  panel(j,title[k],pt,"Pair efficiency",.6,4,j==0?.36:.285);
  draw({{q,"ppg","PPG-16 replay",3},{q,"run","Run 29",1}});
 }
 end("Ordinary and enriched minimum-bias samples use a common pair definition.","Ordinary Run 29 MB (10 million events) and PPG-16 enriched MB (12,000 events). |y_{V^{0}}| #leq 0.5, |z_{prod}| #leq 10 cm, 0.6 to 4 GeV. No KF or daughter p_{T} cut.","07_polyseed");
 start("PPG-16 daughter momentum check","Top panels isolate the 0.20 GeV daughter cut in the PPG-16 replay. Lower panels show G from the full PPG-16 sample.");
 for(int j=0;j<2;j++){
  int k=j?3:0;auto*q=&G.at(id[k]);
  panel(j,title[k]+"  truth bins",pt,"Pair efficiency",.6,4,j?.225:.34);
  draw({{q,"ppg","No threshold",3},{q,"reco20","Both #geq 0.20",1}});
  panel(j+2,title[k]+"  full G","Mother #it{p}_{T} bin  [GeV]","Reco / truth",.6,4,j?.16:.29);
  draw({{q,"G","PPG-16 Polyseed",0}});
 }
 end("This PPG-16 reference compares the daughter momentum threshold and the full-sample correction.","Full G divides KF combinations in reco bins by generated mothers in truth bins. It includes charge and PV cuts plus migration. PPG-16, December 16 MC correction.","08_threshold");
 cv->Print((pdf+"]").c_str());file->Close();return 0;
}catch(exception&e){cerr<<e.what()<<endl;return 2;}
