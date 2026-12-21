// Invariant-mass partitions and efficiencies for the same population.
#include <TROOT.h>
#include <TGaxis.h>
#include <iostream>
#include <TCanvas.h>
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
const string ids[]={"purity","acceptance","tracking","silicon","selection","product","total","all","matched","remaining"};
const char *labels[]={"Purity","Acceptance A/T","Tracking M/A","Silicon S/M","Selection K/M","Product K/T","Total F/T","All selected","Fiducial match","Remaining"};
const char *colors[]={"#145896","#236398","#b85216","#02725d","#764397","#607787","#a91327","#1b2838","#137d72","#c54d27"};
int ink,red;
void text(double x,double y,string s,double sz,int c,int font=42,int align=12){
 TLatex t;t.SetTextFont(font);t.SetTextColor(c);t.SetTextSize(sz);t.SetTextAlign(align);t.SetNDC();t.DrawLatex(x,y,s.c_str());
}
int main(int argc,char**argv)try{
 if(argc!=2)return 1;
 gROOT->SetBatch(kTRUE);gStyle->SetOptStat(0);gStyle->SetGridColor(TColor::GetColor("#bdcbd4"));gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(2.2);gStyle->SetLineScalePS(1.4);
 ink=TColor::GetColor("#152e40");red=TColor::GetColor("#870f23");
 string path=argv[1];load(path+"/efficiency_purity.csv");load(path+"/mass.csv");
 string pdf=path+"/Run29_purity_efficiency.pdf";TFile f((path+"/Run29_purity_efficiency.root").c_str(),"RECREATE");
 TCanvas c("review","",W,H);c.SetCanvasSize(W,H);c.Print((pdf+"[").c_str());
 vector<string> zs={"MB","JC5","Outside5","JC10","Outside10","Inclusive","PCplus5","PCminus5","PC5","PCplus10","PCminus10","PC10"};
 int page=0;
 for(const auto &z:zs){
  bool mb=z=="MB",inc=z=="Inclusive";
  string nm=mb?"Inclusive, minimum bias only":inc?"Inclusive, four samples":z.find("Outside")==0?"Outside JC":z.find("JC")==0?"Jet cone":z.find("PCplus")==0?"PC+":z.find("PCminus")==0?"PC-":"Combined PC";
  if(!mb&&!inc)nm+=string(", jet #it{p}_{T} > ")+(z.back()=='5'?"5":"10")+" GeV/#it{c}";
  auto*folder=f.mkdir(z.c_str());
  for(bool eff:{false,true}){
   ++page;c.Clear();c.cd();
   auto title=string(eff?"Efficiency":"Purity and invariant mass")+"   /   "+nm;
   text(.022,.964,title,.035,red,62);
   text(.975,.96,"sPHENIX   Run 29 MC      "+to_string(page)+" / 24",.019,ink,42,32);
   text(.023,.920,eff?"Truth bins, primary charged decays. Selection already includes silicon. F also accepts matches outside daughter acceptance.":"Reconstructed bins, opposite signs. Both tracks must match daughters of the same fiducial truth parent with the correct decay hypothesis.",.019,ink);
   if(eff){for(int k=1;k<=6;++k)text(.024+.163*(k-1),.878,labels[k],.0185,TColor::GetColor(colors[k]),62);}
   else {
    text(.023,.877,"Purity vs. reconstructed #it{p}_{T}",.019,ink,62);
    text(.345,.877,"Purity vs. reconstructed #eta",.019,ink,62);
    for(int k=7;k<10;k++)text(.634+.122*(k-7),.877,labels[k],.0165,TColor::GetColor(colors[k]),62);
   }
   for(int h=0;h<3;h++){
    auto *sub=folder->GetDirectory(code[h].c_str());if(!sub)sub=folder->mkdir(code[h].c_str());sub->cd();
    auto summary=tables.at(z+"/"+code[h]+"/all").at(0);string rate=eff?"total":"purity";
    string lab=names[h]+string(eff?"   F/T  ":"   P  ")+Form("%.2f%%",summary[rate]*100.);
    double y=.854-h*.261;
    int nc=eff?2:3;
    for(int col=0;col<nc;col++){
     bool mass=col==2,pt=col==0;
     string ax=mass?"mass":pt?"pt":"eta";
     auto &tb=tables.at(z+"/"+code[h]+"/"+ax);
     const double x0=eff?.01+.49*col:col==0?.005:col==1?.316:.627;
     double x1=x0+(eff?.484:mass?.366:.308);
     c.cd();
     auto *pad=new TPad(Form("sub%d_%d_%d",page,h,col),"",x0,y-.254,x1,y);
     pad->SetLeftMargin(mass?.165:eff?.102:.145);pad->SetRightMargin(.038);pad->SetTopMargin(.126);
     pad->SetBottomMargin(.214);pad->SetGridy(!mass);pad->SetTicks();pad->Draw();pad->cd();
     double mx=1.04;
     if(mass)for(auto&r:tb)mx=max(mx,1.14*(r.at("all")+r.at("all_error")));
     auto*frame=pad->DrawFrame(tb.at(0).at("low"),mass?0:-.025,tb.back().at("high"),mx);
     auto *x=frame->GetXaxis(),*ay=frame->GetYaxis();
     x->SetTitle(pt?"#it{p}_{T} (GeV/#it{c})":mass?(h==0?"#it{m}(#pi^{+}#pi^{-}) (GeV/#it{c}^{2})":h==1?"#it{m}(p#pi^{-}) (GeV/#it{c}^{2})":"#it{m}(#bar{p}#pi^{+}) (GeV/#it{c}^{2})"):"#eta");
     ay->SetTitle(eff?"Efficiency":mass?(mb?"Entries / bin":"pb / bin"):"Purity");
     x->SetNdivisions(pt?508:505);ay->SetNdivisions(505);
     for(auto *a:{x,ay}){a->SetLabelSize(.058);a->SetTitleSize(.065);a->SetAxisColor(ink);a->SetLabelColor(ink);a->SetTitleColor(ink);a->CenterTitle();}
     x->SetTitleOffset(1.29);ay->SetTitleOffset(eff?.64:mass?1.16:.88);
     TGaxis::SetMaxDigits(4);
     text(pad->GetLeftMargin()+(mass?.136:0),.937,col==0?lab:names[h]+(mass?(h==0?"   1 MeV/#it{c}^{2} bins":"   0.25 MeV/#it{c}^{2} bins"):string("   ")+(eff?"truth #eta":"reco #eta")),.063,ink,62);
     if(col==0)text(.961,.937,Form("#it{N}_{eff,den} = %.1f",summary[rate+"_neff"]),.052,summary[rate+"_neff"]<20?red:ink,42,32);
     for(int k=mass?7:eff?1:0;k<=(mass?9:eff?6:0);k++){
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
      g->Draw(mass?"LPZ SAME":"LP SAME");sub->cd();g->Write();
     }
    }
   }
   c.cd();
   text(.022,.049,"|#eta(V^{0})| < 1.1, |#it{z}| < 10 cm for reco and #leq 10 cm for truth. 0.5 < #it{p}_{T}(V^{0}) < 5 GeV/#it{c}. No jet cut for inclusive.",.0165,ink);
   text(.022,.021,"Bars show approximate 68% Wilson intervals with effective event counts. Mass errors use event sums in quadrature. Low effective counts limit interpretation.",.016,ink);
   c.Print(pdf.c_str(),("Title:"+z+(eff?" efficiency":" purity")).c_str());
  }
 }
 c.Print((pdf+"]").c_str());f.Close();
}catch(const exception&e){cerr<<e.what()<<endl;return 2;}

