#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <ffaobjects/EventHeader.h>
#include <TFile.h>
#include <TTree.h>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <algorithm>
#include <vector>
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libffaobjects.so)
void ReadHits(int n=1000){
 std::ifstream in("g4.list"); std::string path;in>>path;
 TFile f(path.c_str()); auto *tree=f.Get<TTree>("T"); if (!tree||tree->GetEntries()<n) throw std::runtime_error("Bad G4 input");
 EventHeader* head=nullptr;PHG4TruthInfoContainer *truth=nullptr;PHG4HitContainer *mvtx=nullptr,*intt=nullptr,*tpc=nullptr;
 tree->SetBranchStatus("*",0);
 auto branch=[&](const char* b,auto x){tree->SetBranchStatus(b,1);if(tree->SetBranchAddress(b,x)<0) throw std::runtime_error(b);};
 branch("DST#EventHeader",&head);branch("DST#G4TruthInfo",&truth);
 branch("DST#MVTX#G4HIT_MVTX",&mvtx);branch("DST#INTT#G4HIT_INTT",&intt);branch("DST#TPC#G4HIT_TPC",&tpc);
 std::ofstream os("hits.csv");
 os<<"event,z,t,n_mvtx,n_intt,n_tpc,mvtx_zmean,mvtx_rmin,tpc_rmin,tpc_rmax,tpc_zmin,tpc_zmax,n_tpc_primary_ids,n_tpc_20layers"<<std::endl;
 for (int i=0;i<n;++i){
  if(tree->GetEntry(i)<0 || !head || !truth || !mvtx || !intt || !tpc)throw std::runtime_error("Invalid input");
  const auto *vtx=truth->GetPrimaryVtx(truth->GetPrimaryVertexIndex());
  if(!vtx) throw std::runtime_error("Absent PV");
  double m=0,rmin=1e6,tmin=1e6,tmax=0,zmin=1e6,zmax=-1e6;
  auto hr=mvtx->getHits();
  for(auto k=hr.first;k!=hr.second;++k){
    PHG4Hit *h=k->second; m+=h->get_z(0);rmin=std::min(rmin,double(std::hypot(h->get_x(0),h->get_y(0))));
  }
  hr=tpc->getHits(); std::map<int,std::set<int>> layers;
  for(auto k=hr.first;k!=hr.second;++k){
    PHG4Hit *h=k->second; double r=std::hypot(h->get_x(0),h->get_y(0));
    tmin=std::min(tmin,r); tmax=std::max(tmax,r);
    zmin=std::min(zmin,double(h->get_z(0)));zmax=std::max(zmax,double(h->get_z(0)));
    if(h->get_trkid()>0)layers[h->get_trkid()].insert(h->get_layer());
  }
  int n20=0;for(auto& it:layers)n20+=it.second.size()>=20;
  os<<head->get_EvtSequence()<<','<<std::setprecision(10)<<vtx->get_z()<<','<<vtx->get_t()<<','<<mvtx->size()<<','<<intt->size()<<','<<tpc->size()<<','
    <<(mvtx->size()?m/mvtx->size():NAN)<<','<<(mvtx->size()?rmin:NAN)<<','<<(tpc->size()?tmin:NAN)<<','<<(tpc->size()?tmax:NAN)<<','
    <<(tpc->size()?zmin:NAN)<<','<<(tpc->size()?zmax:NAN)<<','<<layers.size()<<','<<n20<<std::endl;
  if(i%100==0)std::cout<<"Read G4 event "<<i<<std::endl;
 }
}
