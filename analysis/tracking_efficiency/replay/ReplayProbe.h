#pragma once
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/PHG4ParticleSvtxMap.h>
#include <g4eval/SvtxClusterEval.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <ffaobjects/EventHeader.h>
#include <phool/getClass.h>
#include <set>
#include <map>
#include <fstream>
#include <iomanip>
#include <vector>
#include <limits>
#include <cmath>
R__LOAD_LIBRARY(libg4eval.so)
class ReplayProbe final: public SubsysReco
{
 public:
 ReplayProbe(): SubsysReco("LFJetReplayProbe") {}
 int Init(PHCompositeNode*) override {
   events.open("events.csv");
   daughters.open("daughters.csv");
   if (!events||!daughters) return Fun4AllReturnCodes::ABORTRUN;
   events<<"run,segment,event,z,tpc_seeds,si_seeds,combined,both_seeds,tracks,tracks_si,tracks_bc0,truth_keys,linked_tracks,ndaughters,daughters_linked"<<std::endl;
   daughters<<"run,segment,event,tid,pdg,mother_id,mother_pdg,pt,eta,tpc_max,si_max,combo_tpc_max,combo_si_max,fit_max,ntracks,link_max"<<std::endl;
   return 0;
 }
 int process_event(PHCompositeNode* top) override {
   auto* h=findNode::getClass<EventHeader>(top,"EventHeader");
   auto* g=findNode::getClass<PHG4TruthInfoContainer>(top,"G4TruthInfo");
   auto* tpc=findNode::getClass<TrackSeedContainer>(top,"TpcTrackSeedContainer");
   auto* si=findNode::getClass<TrackSeedContainer>(top,"SiliconTrackSeedContainer");
   auto* combined=findNode::getClass<TrackSeedContainer>(top,"SvtxTrackSeedContainer");
   auto* tracks=findNode::getClass<SvtxTrackMap>(top,"SvtxTrackMap");
   auto* links=findNode::getClass<PHG4ParticleSvtxMap>(top,"PHG4ParticleSvtxMap");
   auto* ids=findNode::getClass<std::vector<int>>(top,"LFJetMCTruthDaughterIDs");
   if (!h||!g||!tracks||!links||!links->processed()||!ids||!tpc||!si||!combined){
     std::cerr<<"REPLAY missing node h g tracks links ids tpc si combined "<<!!h<<!!g<<!!tracks<<!!links<<!!ids<<!!tpc<<!!si<<!!combined<<std::endl;
     return Fun4AllReturnCodes::ABORTRUN;
   }
   const auto* vtx=g->GetPrimaryVtx(g->GetPrimaryVertexIndex());
   const double z=vtx?vtx->get_z():NAN;
   std::string key=std::to_string(h->get_RunNumber())+","+std::to_string(recoConsts::instance()->get_IntFlag("RUNSEGMENT"))+","+std::to_string(h->get_EvtSequence())+",";
   std::map<int,int> bestTPC,bestSi,ctpc,csi,fit;
   using Histogram=std::map<int,int>;
   std::map<const TrackSeed*,Histogram> scores;
   SvtxClusterEval clusters(top);
   clusters.set_strict(false);clusters.set_verbosity(0);
   auto score=[&](const TrackSeed* seed)->const Histogram& {
     auto p=scores.emplace(seed,Histogram{});
     if (p.second && seed && !ids->empty())
      for (auto ck=seed->begin_cluster_keys();ck!=seed->end_cluster_keys();++ck)
       for (auto* particle:clusters.all_truth_particles(*ck))
        if (particle) ++p.first->second[particle->get_track_id()];
     return p.first->second;
   };
   auto add=[&](const TrackSeed* seed,Histogram& maxima){
     for(auto [id,n]:score(seed)) maxima[id]=std::max(maxima[id],n);
   };
   int nt=0,ns=0,nc=0,both=0,tsi=0,bc0=0,nd=0;
   for(auto* seed:*tpc) if(seed){++nt;add(seed,bestTPC);}
   for(auto* seed:*si) if(seed){++ns;add(seed,bestSi);}
   for(auto* seed:*combined) if(seed){
     ++nc;
     auto a=seed->get_tpc_seed_index(),b=seed->get_silicon_seed_index();
     auto* t=a<tpc->size()?tpc->get(a):nullptr;
     auto* s=b<si->size()?si->get(b):nullptr;
     both+=(t&&s);
     add(t,ctpc);add(s,csi);
   }
   for(auto it=tracks->begin();it!=tracks->end();++it){
     auto* t=it->second;if(!t)continue;
     tsi+=!!t->get_silicon_seed();bc0+=t->get_crossing()==0;
     auto cnt=score(t->get_tpc_seed());
     for(auto [id,n]:score(t->get_silicon_seed()))cnt[id]+=n;
     for(auto [id,n]:cnt)fit[id]=std::max(fit[id],n);
   }
   std::set<unsigned> bytruth;int keys=0;
   for(auto it=links->begin();it!=links->end();++it){
     ++keys;for(const auto& [w,r]:it->second)bytruth.insert(r.begin(),r.end());
   }
   for (int id:*ids){
     auto* p=g->GetParticle(id);if(!p)return Fun4AllReturnCodes::ABORTRUN;
     auto* m=g->GetParticle(p->get_parent_id());
     auto it=links->find(id);float max=0;size_t n=0;
     if(it!=links->end())for(const auto& [w,r]:it->second){n+=r.size();if(!r.empty())max=std::max(max,float(w));}
     nd+=n>0;double pt=std::hypot(p->get_px(),p->get_py());
     daughters<<key<<id<<","<<p->get_pid()<<","<<p->get_parent_id()<<","<<(m?m->get_pid():0)<<","<<pt<<","<<std::asinh(p->get_pz()/pt)<<","
              <<bestTPC[id]<<","<<bestSi[id]<<","<<ctpc[id]<<","<<csi[id]<<","<<fit[id]<<","<<n<<","<<max<<std::endl;
   }
   events<<key<<std::setprecision(10)<<z<<","<<nt<<","<<ns<<","<<nc<<","<<both<<","<<tracks->size()<<","<<tsi<<","<<bc0<<","<<keys<<","<<bytruth.size()<<","<<ids->size()<<","<<nd<<std::endl;
   return Fun4AllReturnCodes::EVENT_OK;
 }
 private:
   std::ofstream events,daughters;
};
