#pragma once
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <trackbase_historic/PHG4ParticleSvtxMap.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <ffaobjects/EventHeader.h>
#include <fstream>
#include <vector>
#include <cmath>
#include <set>

class TrackTimingProbe : public SubsysReco
{
 std::ofstream rows{"timing.csv"};
 public:
 TrackTimingProbe() : SubsysReco("TrackTimingProbe") {
   rows<<"event,truth_z,si,tpc,combined,tracks,bc0,svtx_vertices,v0_daughters,linked,weight_gt15"<<std::endl;
 }
 int process_event(PHCompositeNode* top) override {
   auto getSeeds=[&](const char* n){
     auto *s=findNode::getClass<TrackSeedContainer>(top,n);
     return s?static_cast<int>(s->size()):-1;
   };
   auto* head=findNode::getClass<EventHeader>(top,"EventHeader");
   auto* truth=findNode::getClass<PHG4TruthInfoContainer>(top,"G4TruthInfo");
   auto* tracks=findNode::getClass<SvtxTrackMap>(top,"SvtxTrackMap");
   auto* verts=findNode::getClass<SvtxVertexMap>(top,"SvtxVertexMap");
   auto* ids=findNode::getClass<std::vector<int>>(top,"LFJetMCTruthDaughterIDs");
   auto* assoc=findNode::getClass<PHG4ParticleSvtxMap>(top,"PHG4ParticleSvtxMap");
   if(!truth||!head||!tracks||!ids||!assoc||!assoc->processed())throw std::runtime_error("Missing input for timing probe");
   auto* pv=truth->GetPrimaryVtx(truth->GetPrimaryVertexIndex());
   int bc0=0,matched=0,above=0;
   for(auto it=tracks->begin();it!=tracks->end();++it)if(it->second->get_crossing()==0)++bc0;
   for(int id:*ids){
     auto it=assoc->find(id);
     if(it==assoc->end())continue;
     bool any=false,pass=false;
     for(auto const &entry:it->second) if(!entry.second.empty()){any=true;pass|=entry.first>15.f;}
     matched+=any;above+=pass;
   }
   rows<<head->get_EvtSequence()<<','<<(pv?pv->get_z():NAN)<<','
       <<getSeeds("SiliconTrackSeedContainer")<<','<<getSeeds("TpcTrackSeedContainer")<<','<<getSeeds("SvtxTrackSeedContainer")<<','
       <<tracks->size()<<','<<bc0<<','<<(verts?int(verts->size()):-1)<<','<<ids->size()<<','<<matched<<','<<above<<std::endl;
   return 0;
 }
};
