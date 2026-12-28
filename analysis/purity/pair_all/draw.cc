#include "../../style/MC29Style.h"
// Invariant-mass partitions and efficiencies for the same population.
#include <TROOT.h>
#include <TGaxis.h>
#include <iostream>
#include <TCanvas.h>
#include <TArrow.h>
#include <TLine.h>
#include <TNamed.h>
#include <TStyle.h>
#include <TColor.h>
#include <TGraphAsymmErrors.h>
#include <TLatex.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TFile.h>
#include <TMath.h>
#include <cmath>
#include <string>
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <map>
#include <vector>
#include <filesystem>
using namespace std;
using Row=map<string,double>;
using Data=vector<Row>;
map<string,Data> tables;
vector<string> split(string line){vector<string>v;istringstream is(line);string w;while(getline(is,w,','))v.push_back(w);return v;}
void load(const string &fn){
 ifstream in(fn);string l;if(!getline(in,l))throw runtime_error(fn);auto k=split(l);
 while(getline(in,l)){
  auto v=split(l);Row r;
  for(unsigned j=3;j<v.size();j++)if(!v[j].empty())r[k[j]]=stod(v[j]);
  tables[v[0]+"/"+v[1]+"/"+v[2]].push_back(r);
 }
}
const int W=1700,H=1140;
const string code[]={"Kshort","Lambda","LambdaBar"},names[]={"K_{S}^{0}","#Lambda","#bar{#Lambda}"};
const string ids[]={"purity","acceptance","tracking","silicon","selection","after_silicon","total","all","matched","remaining"};
const char *labels[]={"Purity","Acceptance A/T","Tracking Pair/A","Silicon S/Pair","Selection F/Pair","After silicon F/S","Total F/T","All selected","Fiducial match","Remaining"};
const char *colors[]={"#145896","#236398","#b85216","#02725d","#764397","#607787","#a91327","#1b2838","#137d72","#c54d27"};
int ink,red;
void text(double x,double y,string s,double sz,int c,int font=42,int align=12){
 TLatex t;t.SetTextFont(42);t.SetTextColor(c);t.SetTextSize(sz);t.SetTextAlign(align);t.SetNDC();t.DrawLatex(x,y,s.c_str());
}
int main(int argc,char**argv)try{
 if(argc!=2)return 1;
 lfmcplot::init();gStyle->SetOptStat(0);gStyle->SetGridColor(TColor::GetColor("#bdcbd4"));gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(0);gStyle->SetLineScalePS(1.4);
 ink=TColor::GetColor("#152e40");red=TColor::GetColor("#870f23");
 string path=argv[1];load(path+"/efficiency_purity.csv");load(path+"/mass.csv");
 string pdf=path+"/Run29_purity_efficiency.pdf";TFile f((path+"/Run29_purity_efficiency.root").c_str(),"RECREATE");
 TNamed("purity_definition","P = matched / all, strict signal window in reconstructed mass only. See signal_low and signal_high arrows. F/T uses the full fit interval.").Write();
 TCanvas c("review","",W,H);c.SetCanvasSize(W,H);c.Print((pdf+"[").c_str());
 vector<string> zs={"MB","JC5","Outside5","JC10","Outside10","Inclusive","PCplus5","PCminus5","PC5","PCplus10","PCminus10","PC10"};
 int page=0;
 for(const auto &z:zs){
  bool mb=z=="MB",inc=z=="Inclusive";
  string nm=mb?"Inclusive, minimum bias only":inc?"Inclusive, four samples":z.find("Outside")==0?"Outside JC":z.find("JC")==0?"Jet cone":z.find("PCplus")==0?"PC+":z.find("PCminus")==0?"PC-":"Combined PC";
  if(!mb&&!inc)nm+=string(", jet #it{p}_{T} > ")+(z.back()=='5'?"5":"10")+" GeV";
  auto*folder=f.mkdir(z.c_str());
  for(int view:{0,1,2}){
   bool eff=view!=0;
   ++page;c.Clear();c.cd();
   auto title=string(view==1?"Efficiency vs. truth p_{T}":view==2?"Efficiency vs. truth #eta":"Purity and invariant mass")+"   /   "+nm;
   text(.975,.962,title,.025,kBlack,42,32);
   text(.022,.978,"#it{#bf{sPHENIX}} Simulation Internal",.024,kBlack);text(.022,.949,"p+p, #sqrt{s} = 200 GeV  /  Run 29",.021,kBlack);
   text(.023,.920,eff?"T counts primary decays before the mother #eta cut. A requires |#eta_{V^{0}}| < 1.1. No truth daughter cuts. Silicon matching is included in F/Pair.":"P = matched / all opposite-sign candidates between the arrows. The spectra retain all mass bins, including sidebands.",.019,ink);
   if(eff){
    const double xpos[]={0.,.038,.211,.375,.529,0.,.764};
    for(int k:{1,2,3,4,6})text(xpos[k],.878,labels[k],.019,TColor::GetColor(colors[k]),62);
   }
   else {
    text(.023,.877,"Purity vs. reconstructed #it{p}_{T}",.019,ink,62);
    text(.345,.877,"Purity vs. reconstructed #eta",.019,ink,62);
    for(int k=7;k<10;k++)text(.634+.122*(k-7),.877,labels[k],.0165,TColor::GetColor(colors[k]),62);
   }
   for(int h=0;h<3;h++){
    auto *sub=folder->GetDirectory(code[h].c_str());if(!sub)sub=folder->mkdir(code[h].c_str());sub->cd();
    auto summary=tables.at(z+"/"+code[h]+"/all").at(0);string rate=eff?"total":"purity";
    string lab=names[h]+string(eff?"   F/T  ":"   P  ")+(summary.count(rate)?Form("%.2f%%",summary.at(rate)*100.):"n/a");
    double y=.854-h*.261;
    int nc=3;
    for(int col=0;col<nc;col++){
     bool mass=!eff&&col==2,pt=eff?view==1:col==0;
     string ax=mass?"mass":pt?"pt":"eta";
     auto &tb=tables.at(z+"/"+code[h]+"/"+ax);
     const double x0=eff?.005+.331*col:col==0?.005:col==1?.316:.627;
     double x1=x0+(eff?.326:mass?.366:.308);
     c.cd();
     auto *pad=new TPad(Form("sub%d_%d_%d",page,h,col),"",x0,y-.254,x1,y);
     pad->SetLeftMargin(mass?.165:eff?.151:.145);pad->SetRightMargin(.038);pad->SetTopMargin(.126);
     pad->SetBottomMargin(.214);pad->SetGridy(0);pad->SetTicks(1,1);pad->Draw();pad->cd();
     const int first=eff?(col==0?1:col==1?3:6):(mass?7:0);
     const int last=eff?(col==0?2:col==1?4:6):(mass?9:0);
     double mx=1.04;
     if(eff&&col){
      double cap=0.;
      for(const auto &who:code)for(const auto&r:tables.at(z+"/"+who+"/"+ax))
       for(int k=first;k<=last;k++)if(r.count(ids[k]))cap=max(cap,r.at(ids[k])+r.at(ids[k]+"_plus"));
      for(double range:{.1,.2,.3,.4,.5,.6,.8,1.})if(cap<=range+1e-9){mx=range*1.04;break;}
     }
     double ymin=-.025*mx;
     if(eff)for(const auto& r:tb)for(int k=first;k<=last;++k){
      if(k==5 || !r.count(ids[k]))continue;
      mx=max(mx,1.08*(r.at(ids[k])+r.at(ids[k]+"_plus")));
      ymin=min(ymin,1.08*(r.at(ids[k])-r.at(ids[k]+"_minus")));
     }
     if(mass)for(auto&r:tb)mx=max(mx,1.36*(r.at("all")+r.at("all_error")));
     auto*frame=pad->DrawFrame(tb.at(0).at("low"),mass?0:ymin,tb.back().at("high"),mx);
     auto *x=frame->GetXaxis(),*ay=frame->GetYaxis();
     x->SetTitle(pt?"#it{p}_{T} [GeV]":mass?(h==0?"#it{m}(#pi^{+}#pi^{-}) [GeV]":h==1?"#it{m}(p#pi^{-}) [GeV]":"#it{m}(#bar{p}#pi^{+}) [GeV]"):"#eta");
     ay->SetTitle(eff?"Efficiency":mass?(mb?(h==0?"Entries / 1 MeV":"Entries / 0.25 MeV"):(h==0?"pb / 1 MeV":"pb / 0.25 MeV")):"Purity");
     x->SetNdivisions(pt?508:505);ay->SetNdivisions(505);
     for(auto *a:{x,ay}){a->SetLabelSize(.058);a->SetTitleSize(.065);a->SetAxisColor(ink);a->SetLabelColor(ink);a->SetTitleColor(ink);a->CenterTitle();}
     x->SetTitleOffset(1.29);ay->SetTitleOffset(eff?.93:mass?1.16:.88);
     TGaxis::SetMaxDigits(4);
     if(mass){
      const double left=summary.at("purity_mass_low"),right=summary.at("purity_mass_high");
      const int bound=TColor::GetColor("#643695");
      text(.312,.936,names[h]+Form("   %.3f < #it{m} < %.3f GeV",left,right),.058,bound);
      for(const double m:{left,right}){
       TLine guide(m,0.,m,.79*mx);
       guide.SetLineColor(TColor::GetColor("#afa1c8"));guide.SetLineStyle(7);guide.SetLineWidth(1);
       guide.DrawClone();
       TArrow arrow(m,.950*mx,m,.785*mx,.016,"|>");
       arrow.SetAngle(36);arrow.SetLineWidth(3);arrow.SetLineColor(bound);arrow.SetFillColor(bound);
       arrow.DrawClone();
       sub->cd();arrow.Write(m==left?"signal_low":"signal_high");
      }
     }else text(pad->GetLeftMargin()+(mass?.136:0),.937,eff?(col==2?lab:names[h]):col==0?lab:names[h]+(mass?(h==0?"   1 MeV bins":"   0.25 MeV bins"):string("   ")+(eff?"truth #eta":"reco #eta")),.063,ink,62);
     if((eff&&col==2)||(!eff&&col==0))text(.961,.937,Form("#it{N}_{eff,den} = %.1f",summary[rate+"_neff"]),.052,summary[rate+"_neff"]<20?red:ink,42,32);
     for(int k=first;k<=last;k++){
      if(k==5)continue; // Silicon is a diagnostic, not an additional efficiency factor.
      const string id=ids[k];auto*g=new TGraphAsymmErrors();
      g->SetName((id+"_"+ax).c_str());g->SetTitle(labels[k]);
      for(auto &r:tb){
       if(!r.count(id))continue;
       auto i=g->GetN();double width=(r["high"]-r["low"])*.5;
       g->SetPoint(i,r["low"]+width,r[id]);
       g->SetPointError(i,mass?0:width,mass?0:width,mass? r[id+"_error"]:r[id+"_minus"],mass?r[id+"_error"]:r[id+"_plus"]);
      }
      auto co=TColor::GetColor(colors[k]);g->SetLineColor(co);g->SetMarkerColor(co);
      const int mk[]={20,21,20,22,23,25,24,20,24,25};
      g->SetMarkerStyle(mk[k]);g->SetMarkerSize(mass?.38:eff?.72:1.04);
      g->SetLineWidth(k==7?2:k==6?2:1);g->SetBit(kCanDelete);
      g->Draw(mass?"LPZ SAME":g->GetN()==int(tb.size())?"LP SAME":"P SAME");sub->cd();g->Write();
     }
     pad->RedrawAxis();
     pad->Modified();
    }
   }
   c.cd();
   text(.022,.049,eff?"(A/T) #times (Pair/A) #times (F/Pair) = F/T. Truth |z| #leq 10 cm. 0.5 < p_{T} < 5 GeV. No narrow mass cut on F.":"Matched daughters share one fiducial truth mother. Reco |#eta| < 1.1, |z| < 10 cm. Truth |z| #leq 10 cm. 0.5 < p_{T} < 5 GeV.",.0165,ink);
   text(.022,.021,eff?"Pair/A uses weighted subset errors. Other measured efficiencies use 68% Wilson intervals. The #eta panels show only the fiducial region.":"Purity uses 68% Wilson intervals with effective event counts in each signal window. Mass errors use event sums in quadrature.",.016,ink);
   lfmcplot::finish(c);c.Print(pdf.c_str(),("Title:"+z+(view==1?" efficiency pt":view==2?" efficiency eta":" purity")).c_str());
  }
 }
 c.Print((pdf+"]").c_str());f.Close();
}catch(const exception&e){cerr<<e.what()<<endl;return 2;}


