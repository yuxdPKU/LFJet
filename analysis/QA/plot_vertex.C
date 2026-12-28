#include "../style/DataPanels.h"
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TLegend.h>
#include <fstream>
#include <cmath>
#include <stdexcept>
namespace {
void vertex_frame(TH1 &h,const TString &dir,bool oo){
  const TString key=h.GetName();
  const bool map=h.GetDimension()==2;
  TCanvas c("vertex_frame","",1070,823);
  if(map){
    lfplot::colorPanel(h,false,true,.19);
    lfplot::shared(oo,"Vertex selection",key=="xy"?"Selected SVTX":"Selected SVTX and first valid MBD",.16);
    lfplot::note(.955,.842,"Events / bin",.031,32);
  } else {
    if(key=="type"){
      int i=0;
      for(auto t:{"SVTX + MBD","Unpaired MBD","No valid MBD"})h.GetXaxis()->SetBinLabel(++i,t);
    }
    lfplot::series({&h},key=="tracks"||key=="bc0"||key=="eligible");
    lfplot::stamp(oo);
    lfplot::note(.92,.894,"Vertex selection",.038,32);
    const char *label=key=="svtx_z"||key=="bc0"?"SVTX, crossing 0":
      key=="eligible"?"SVTX, crossing 0, |z| < 10 cm":key=="mbd_z"?"All finite MBD vertices":
      key=="flow"?"Event cut flow":key=="dz"?"SVTX z #minus first finite MBD z":"Selected SVTX vertex";
    lfplot::note(.92,.827,label,.034,32);
  }
  lfplot::save(c,dir+"/"+key+".png");
}
}

void plot_vertex(const char* input,const char* output,int run=0){
 lfplot::init();
 gSystem->mkdir(output,true);
 TString dir(output);
 if(run){
 TFile f(Form("%s/all_vertex_qa_%d.root",input,run));
 auto t=f.Get<TTree>("VertexQA"); if(!t)throw std::runtime_error("Missing VertexQA");
 TTreeReader r(t);
 TTreeReaderArray<float> z(r,"svtx_z"),m(r,"mbd_z"),x(r,"svtx_x"),y(r,"svtx_y");
 TTreeReaderArray<short> bc(r,"svtx_crossing");
 TTreeReaderArray<unsigned> n(r,"svtx_ntracks"),key(r,"svtx_key");
 TTreeReaderValue<bool> pass(r,"passed"),pair(r,"has_mbd_match");
 TTreeReaderValue<unsigned> selected(r,"selected_svtx_key");
 TFile out(Form("%s/v%d.root",output,run),"RECREATE");
 TH1D flow("flow","Vertex selection;Requirement;Events",5,0,5),n0("bc0","Crossing 0;SVTX vertices per event;Events",15,-.5,14.5),nz("eligible","Crossing 0, |z| < 10 cm;Eligible vertices per event;Events",15,-.5,14.5),nt("tracks","Selected SVTX;Associated tracks;Events",100,0,100);
 TH1D sv("svtx_z","All crossing-0 SVTX vertices;z [cm];Vertices",160,-40,40),mb("mbd_z","All finite MBD vertices;z [cm];Vertices",160,-40,40),sel("selected_z","Selected SVTX;z [cm];Events",100,-10,10),dz("dz","Selected SVTX minus first finite MBD;#Delta z [cm];Events",160,-40,40);
 TH2D xy("xy","Selected SVTX;x [cm];y [cm]",120,-.4,.4,120,-.4,.4),corr("z_corr","First finite MBD vs selected SVTX;SVTX z [cm];MBD z [cm]",100,-10,10,160,-40,40);
 TH1D type("type","Selected PV;Association;Events",3,0,3);
 while(r.Next()){
  flow.Fill(.5); int k=0,a=0,win=-1;double ref=NAN;
  for(float q:m)if(std::isfinite(q)){mb.Fill(q);if(!std::isfinite(ref))ref=q;}
  for(unsigned i=0;i<z.GetSize();++i)if(!bc[i]&&std::isfinite(z[i])){
   k++;sv.Fill(z[i]);if(std::abs(z[i])>=10)continue;a++;
   if(win<0||n[i]>n[win]||(n[i]==n[win]&&key[i]<key[win]))win=i;
  }
  n0.Fill(k);nz.Fill(a);if(k)flow.Fill(1.5);if(a)flow.Fill(2.5);
  if(!*pass)continue;
  if(win<0||key[win]!=*selected)throw std::runtime_error("PV ranking mismatch");
  flow.Fill(3.5);if(*pair)flow.Fill(4.5);
  type.Fill(*pair?.5:std::isfinite(ref)?1.5:2.5);
  sel.Fill(z[win]);xy.Fill(x[win],y[win]);nt.Fill(n[win]);
  if(std::isfinite(ref)){corr.Fill(z[win],ref);dz.Fill(z[win]-ref);}
 }
 if(flow.GetEntries()==0||flow.GetBinContent(1)!=t->GetEntries())throw std::runtime_error("Incomplete input");
 out.Write();return;
 }
 TFile f(dir+"/vertexQA.root","UPDATE");gStyle->SetOptStat(0);
 std::ofstream csv((dir+"/counts.csv").Data());csv<<"histogram,bin,events\n";
 for(auto name:{"flow","type","bc0","eligible","tracks","svtx_z","mbd_z","selected_z","dz","xy","z_corr"}){
 auto h=f.Get<TH1>(name);if(!h)throw std::runtime_error(name);
 int i=0;if(TString(name)=="flow")for(auto label:{"All","BC 0","|z| < 10","Selected","Also paired"})h->GetXaxis()->SetBinLabel(++i,label);
 if(TString(name)=="type")for(auto label:{"SVTX + MBD","SVTX, MBD unpaired","SVTX, no valid MBD"})h->GetXaxis()->SetBinLabel(++i,label);
 if(i)for(int j=1;j<=i;++j)csv<<name<<","<<j<<","<<(long long)h->GetBinContent(j)<<"\n";
 h->Write(name,TObject::kOverwrite);
 vertex_frame(*h,dir,dir.Contains("run3oo") || TString(input).Contains("run3oo"));
 }
}
