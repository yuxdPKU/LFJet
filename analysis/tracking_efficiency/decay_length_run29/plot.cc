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
const string pt="Truth #it{p}_{T}(V^{0})  (GeV/#it{c})";
int primary,light,col[7];TFile* file;string pdf,target;int page=0;
TCanvas *cv;
void label(double x,double y,const string& v,double size,int c,int font=42,int align=12){
 TLatex t;t.SetNDC();t.SetTextAlign(align);t.SetTextSize(size);t.SetTextFont(font);t.SetTextColor(c);t.DrawLatex(x,y,v.c_str());
}
void start(const string& name,const string& sub){
 cv->cd();cv->Clear();++page;
 label(.03,.942,name,.044,col[1],62);label(.97,.945,Form("sPHENIX    /    Run 29 MB       %02d",page),.021,primary,62,32);
 label(.031,.883,sub,.024,primary);
}
void end(const string& s,const string& f,string tag){
 cv->cd();label(.031,.097,s,.024,primary,62);label(.031,.043,f,.019,light);
 cv->Update();cv->Print(pdf.c_str(),("Title:"+tag).c_str());cv->Print((target+"/"+tag+".png").c_str());
}
int panelid;
void panel(int i,string t,string x,string y,double xmin,double xmax,double ymax,double ymin=0,bool log=false){
 panelid=i;cv->cd();double l=.017+.492*(i%2),b=.507-.358*(i/2);
 auto*p=new TPad(Form("p%d_%d",page,i),"",l,b,l+.475,b+.348);
 p->SetLeftMargin(.135);p->SetRightMargin(.036);p->SetTopMargin(.17);p->SetBottomMargin(.192);p->SetGridy();p->SetTicks(1,1);p->SetLogy(log);p->Draw();p->cd();
 auto*h=p->DrawFrame(xmin,ymin,xmax,ymax);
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
 gROOT->SetBatch(kTRUE);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetGridColor(TColor::GetColor("#c9d5de"));gStyle->SetEndErrorSize(2.5);gStyle->SetLineScalePS(1.6);
 primary=TColor::GetColor("#162d42");light=TColor::GetColor("#415769");
 const char* pal[]={"#145eaa","#a3062d","#007c65","#27394b","#9169b0","#cb7d22","#457484"};
 for(int i=0;i<7;i++)col[i]=TColor::GetColor(pal[i]);
 pdf=target+"/silicon.pdf";
 file=new TFile((target+"/silicon.root").c_str(),"RECREATE");
 cv=new TCanvas("cv","",1750,1150);cv->SetCanvasSize(1750,1150);cv->Print((pdf+"[").c_str());
 const string bands="Run 29 inclusive MB, 10 million events. Charged primary decays, |#eta| < 1.1, production |z| #leq 10 cm, 0.5 < p_{T} < 5 GeV/c. No jet selection.";
 const string rtitle="Decay radius from detector axis  (cm)";
 const string l3="3D flight distance L  (cm)",lxy="Transverse flight distance L_{xy}  (cm)";
 start("Truth decay lengths and silicon efficiency","L and L_{xy} measure the displacement from the production point to the decay point. S/M uses the decays with two matched tracks.");
 for(int i:{0,1}){
  string a=i?"Lxy":"L3D",x=i?lxy:l3;
  panel(i,i?"Transverse displacement":"3D displacement",x,"Fraction / cm",0,50,.36,.00001,true);
  draw(species(F,a,"densityT"));
  panel(i+2,i?"Silicon vs. L_{xy}":"Silicon vs. L",x,"S / M",0,12,.96);
  draw(species(F,a,"S_M"),12.);
 }
 end("A pair passes S if both tracks have at least one MVTX cluster and one INTT cluster each.",bands,"01_lengths");
 start("Where silicon matching falls","The detector layers follow the radius R = #sqrt{x_{decay}^{2} + y_{decay}^{2}}. The primary vertex can be offset, so R can differ from L_{xy}.");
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
 end("Dashed lines show the three MVTX radii (purple) and four INTT sensor radii (orange).","Nominal radii in cm from PHG4MvtxDefs and PHG4InttSubsystem. MVTX 2.52, 3.34, 4.15. INTT 7.18, 7.73, 9.68, 10.26. R uses detector coordinates.","02_radius");
 start("How many MVTX clusters do matched pairs carry?","V counts pairs with MVTX on both tracks. Every V pair also meets a two-cluster minimum per track in this sample.");
 for(int j:{0,1}){
  auto*d=&F.at(id[j]+"/R");
  panel(j,title[j]+"  MVTX on each track",rtitle,"Fraction of M",0,5,1.04);
  layers(1.04,true);draw({{d,"V_M","#geq 1 each",0},{d,"three_M","#geq 3 each",1}},5);
  panel(2+j,title[j]+"  two silicon detectors",rtitle,"Fraction of M",0,5,1.04);
  layers(1.04,true);draw({{d,"V_M","MVTX",0},{d,"S_M","MVTX + INTT",2}},5);
 }
 end("Among pairs with MVTX on both tracks, the INTT cut retains 97.2% of K_{S}^{0} and 96.8% of #Lambda decays.","Counts refer to clusters associated with the matched tracks. The fall near layer 2 is consistent with limited seed formation. No individual layer efficiency follows from these ratios.","03_clusters");
 for(int a:{0,1}){
  string ax=a?"eta":"pt",xlabel=a?"Truth #eta(V^{0})":pt;
  start(a?"Silicon efficiency across pseudorapidity":"Why the efficiency changes with momentum","Early decays occur inside the first nominal MVTX layer (R < 2.523 cm). The lower left panel conditions on these decays.");
  const string titles[]={"All matched pairs","Early decays among pairs","Silicon for early decays","Pair tracking before silicon"};
  const string keys[]={"S_M","inner","pass","M_T"},ys[]={"S / M","M_{early} / M","S_{early} / M_{early}","M / T"};
  for(int j=0;j<4;j++){
   panel(j,titles[j],xlabel,ys[j],a?-1.1:.5,a?1.1:5,j==0?.61:1.06);
   draw(species(P,ax,keys[j]));
  }
  end(a?"Across #eta, the share of early decays stays near 32% for #Lambda and 44% for K_{S}^{0} among matched pairs.":"As p_{T} rises, fewer matched pairs come from decays inside the first layer. The highest bins have limited MB statistics.",bands,a?"05_eta":"04_pt");
 }

 start("What changes between the two Run 29 figures?","The December 18 M/T curve has no silicon cut. The October PPG-16 definition counts only pairs with a silicon cluster on each track.");
 for(int j=0;j<2;j++){
   auto*q=&O.at(id[j]);
   for(auto&r:*q)r["ppgref"]=r.at("ppg");
   panel(j,title[j]+"  Table 3 cuts",pt,"Efficiency",.5,4,1.06);
   draw({{q,"M_T","Pair / T",3},{q,"anySi_T","Silicon / T",1}});
   panel(j+2,title[j]+"  joint efficiency",pt,"Efficiency",.5,4,.225);
   draw({{q,"ppgref","PPG-16 Table 3",3},{q,"anySi_T","Run 29",1}});
 }
 end("With |y| < 1 and no production-z cut, silicon reduces #Lambda efficiency from 44.6% to 7.29% and K_{S}^{0} from 60.1% to 12.89%.","October 19 note, Section 4.1 and Table 3. All panels use the same truth p_{T} bins. Run 29 MB requires weight > 15 on both distinct tracks. No daughter p_{T} cut.","06_note");
 start("Polyseed with a common pair definition","One primary mother per truth bin. Each daughter needs a distinct track with weight > 15, an MVTX cluster and a common valid crossing.");
 for(int j=0;j<4;j++){
  const int k=vector<int>{0,3,1,2}[j];auto*q=&G.at(id[k]);
  panel(j,title[k],pt,"Pair efficiency",.6,4,j==0?.36:.285);
  draw({{q,"ppg","PPG-16 replay",3},{q,"run","Run 29",1}});
 }
 end("Run 29 exceeds the enriched sample in 14 of 15 bins for both K_{S}^{0} and the combined #Lambda sample. Sample differences remain.","Ordinary Run 29 MB (10 million events) and PPG-16 enriched MB (12,000 events). |y| #leq 0.5, |z_{prod}| #leq 10 cm, 0.6 to 4 GeV/c. No KF or daughter p_{T} cut.","07_polyseed");
 start("Low-momentum #Lambda pairs and the daughter cut","Top panels isolate the 0.20 GeV/c daughter cut in the PPG-16 replay. Lower panels show G from the full PPG-16 sample.");
 for(int j=0;j<2;j++){
  int k=j?3:0;auto*q=&G.at(id[k]);
  panel(j,title[k]+"  truth bins",pt,"Pair efficiency",.6,4,j?.225:.34);
  draw({{q,"ppg","No threshold",3},{q,"reco20","Both #geq 0.20",1}});
  panel(j+2,title[k]+"  full G","Mother #it{p}_{T} bin  (GeV/#it{c})","Reco / truth",.6,4,j?.16:.29);
  draw({{q,"G","PPG-16 Polyseed",0}});
 }
 end("At 0.6-0.7 GeV/c the #Lambda + #bar{#Lambda} pair rate falls from 11.72% to 2.76%. The full G in that bin is 3.43%.","Full G divides KF combinations in reco bins by generated mothers in truth bins. It includes charge and PV cuts plus migration. PPG-16, December 16 MC correction.","08_threshold");
 cv->Print((pdf+"]").c_str());file->Close();return 0;
}catch(exception&e){cerr<<e.what()<<endl;return 2;}

