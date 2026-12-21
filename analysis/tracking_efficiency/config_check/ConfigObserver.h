#pragma once
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/PHG4ParticleSvtxMap.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeed.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <g4main/PHG4Particle.h>
#include <ffaobjects/EventHeader.h>
#include <iomanip>
#include <fstream>
#include <set>
#include <vector>
#include <cmath>
#include <limits>
class ConfigObserver final:public SubsysReco
{
  std::ofstream e{"events.csv"}, l{"links.csv"}, t{"tracks.csv"};
 public:
  ConfigObserver():SubsysReco("ConfigObserver"){
    e<<std::setprecision(12)<<"event,truth_z,tpc_seeds,si_seeds,combined,ntracks,ndaughters,nlinks"<<std::endl;
    t<<std::setprecision(12)<<"event,rid,x,y,z,px,py,pz,bc,nMVTX,nINTT,nTPC,nTPOT,si_seed,tpc_seed"<<std::endl;
    l<<std::setprecision(12)<<"event,mid,tid,pdg,rid,weight"<<std::endl;
  }
  int process_event(PHCompositeNode* top) override {
    auto *h=findNode::getClass<EventHeader>(top,"EventHeader");
    auto *truth=findNode::getClass<PHG4TruthInfoContainer>(top,"G4TruthInfo");
    auto *tracks=findNode::getClass<SvtxTrackMap>(top,"SvtxTrackMap");
    auto *ids=findNode::getClass<std::vector<int>>(top,"LFJetMCTruthDaughterIDs");
    auto *map=findNode::getClass<PHG4ParticleSvtxMap>(top,"PHG4ParticleSvtxMap");
    if(!h||!truth||!tracks||!ids||!map||!map->processed())throw std::runtime_error("Missing association input");
    auto *pv=truth->GetPrimaryVtx(truth->GetPrimaryVertexIndex());
    if(!pv)throw std::runtime_error("Missing truth PV");
    auto seeds=[top](const char* n){auto*c=findNode::getClass<TrackSeedContainer>(top,n);return c?int(c->size()):-1;};
    const int ev=h->get_EvtSequence();
    unsigned nt=0,nl=0;
    for(auto it=tracks->begin();it!=tracks->end();++it){
      auto *a=it->second;if(!a)throw std::runtime_error("null track");
      int m=0,i=0,p=0,o=0;
      std::set<TrkrDefs::cluskey> visited;
      for(const TrackSeed* s:{a->get_silicon_seed(),a->get_tpc_seed()}) if(s)
        for(auto j=s->begin_cluster_keys();j!=s->end_cluster_keys();++j)if(visited.insert(*j).second){
          auto det=TrkrDefs::getTrkrId(*j);m+=det==TrkrDefs::mvtxId;i+=det==TrkrDefs::inttId;
          p+=det==TrkrDefs::tpcId;o+=det==TrkrDefs::micromegasId;
        }
      t<<ev<<','<<a->get_id()<<','<<a->get_x()<<','<<a->get_y()<<','<<a->get_z()<<','<<a->get_px()<<','<<a->get_py()<<','<<a->get_pz()<<','<<a->get_crossing()<<','<<m<<','<<i<<','<<p<<','<<o<<','<<bool(a->get_silicon_seed())<<','<<bool(a->get_tpc_seed())<<'\n';
      ++nt;
    }
    for(int tid:*ids){
      auto *d=truth->GetParticle(tid); if(!d)throw std::runtime_error("null truth daughter");
      const int mid=d->get_parent_id();
      auto it=map->find(tid); bool seen=false;
      auto fill=[&](long long rid,float weight){l<<ev<<','<<mid<<','<<tid<<','<<d->get_pid()<<','<<rid<<','<<weight<<'\n';++nl;};
      if(it!=map->end())for(const auto &[w,trackids]:it->second)for(const auto rid:trackids){fill(rid,w);seen=true;}
      if(!seen)fill(-1,0);
    }
    t.flush();l.flush();
    e<<ev<<','<<pv->get_z()<<','<<seeds("TpcTrackSeedContainer")<<','<<seeds("SiliconTrackSeedContainer")<<','<<seeds("SvtxTrackSeedContainer")<<','<<nt<<','<<ids->size()<<','<<nl<<std::endl;
    if(!e||!t||!l)throw std::runtime_error("Observer I/O error");
    return 0;
  }
};
