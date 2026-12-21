#include <g4main/PHG4HitContainer.h>
#include <ffaobjects/EventHeaderv1.h>
#include <TTree.h>
#include <TFile.h>
#include <iostream>
#include <fstream>
#include <map>
#include <cmath>
#include <array>
#include <stdexcept>



void HitsByTruthZ(const char* source,const char* truthfile,const char* output)
{
 TFile in(source,"READ"),truth(truthfile,"READ");
 auto* t=in.Get<TTree>("T"); auto* tt=truth.Get<TTree>("truth_jet");
 if(!t||!tt||t->GetEntries()!=1000||tt->GetEntries()!=1000) throw std::runtime_error("wrong segment");
 int evt=-1; double z=0;
 std::map<int,double> zs;
 tt->SetBranchStatus("*",0);
 tt->SetBranchStatus("event",1);tt->SetBranchStatus("truth_pv_z",1);
 if(tt->SetBranchAddress("event",&evt)<0||tt->SetBranchAddress("truth_pv_z",&z)<0)throw std::runtime_error("truth branches");
 for(int i=0;i<1000;++i){
   if(tt->GetEntry(i)<=0||!zs.emplace(evt,z).second||!std::isfinite(z))throw std::runtime_error("key");
 }
 t->SetBranchStatus("*",0);
 EventHeaderv1* h=nullptr;
 t->SetBranchStatus("DST#EventHeader",1);
 if(t->SetBranchAddress("DST#EventHeader",&h)<0)throw std::runtime_error("header");
 PHG4HitContainer* hits[3]{};
 int j=0;
 for(const char* key:{"DST#MVTX#G4HIT_MVTX","DST#INTT#G4HIT_INTT","DST#TPC#G4HIT_TPC"}){
  t->SetBranchStatus(key,1);
  if(t->SetBranchAddress(key,&hits[j++])<0)throw std::runtime_error(key);
 }
 std::ofstream log(output);
 log<<"event,z,mvtx,intt,tpc\n";
 for(int i=0;i<1000;i++){
  if(t->GetEntry(i)<=0||!h||!hits[0]||!hits[1]||!hits[2])throw std::runtime_error("corrupt input");
  int id=h->get_EvtSequence();
  log<<id<<','<<zs.at(id);
  zs.erase(id);
  for(auto *hit:hits) log<<','<<hit->size();
  log<<std::endl;
 }
}

int main(int argc,char**argv){ HitsByTruthZ(argv[1],argv[2],argv[3]);return 0;}
