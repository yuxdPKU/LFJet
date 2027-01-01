// Diagnostic only. Never update the original track or feed truth into the fit.
#pragma once
#include <trackreco/ActsPropagator.h>
#include <trackbase/ActsGeometry.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <ffaobjects/EventHeader.h>
#include <phool/getClass.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <vector>
#include <string>
#include <stdexcept>
class JetSVCheck : public SubsysReco {
 struct Target { std::string task; int slot,seq; double x,y,z; };
 std::map<int,std::vector<Target>> target;
 std::ofstream rows;
 public:
 JetSVCheck(): SubsysReco("JetSVCheck"),rows("acts.csv"){
   std::ifstream src("sv.dat");Target t;
   while(src>>t.task>>t.slot>>t.seq>>t.x>>t.y>>t.z)target[t.seq].push_back(t);
   if(!src.eof()||target.size()!=18||!rows)throw std::runtime_error("Invalid target list or output");
   rows<<"task,slot,event,id,charge,bc,vid,has_vertex,x0,y0,z0,pt0,eta0,phi0,status,path_cm,pt,eta,phi,x,y,z,dxy,dz\n"<<std::setprecision(14);
 }
 int process_event(PHCompositeNode *top) override {
   auto *eh=findNode::getClass<EventHeader>(top,"EventHeader");
   auto *tr=findNode::getClass<SvtxTrackMap>(top,"SvtxTrackMap");
   auto *vm=findNode::getClass<SvtxVertexMap>(top,"SvtxVertexMap");
   auto *geo=findNode::getClass<ActsGeometry>(top,"ActsGeometry");
   if(!eh||!tr||!vm||!geo||!geo->geometry().magField||!target.count(eh->get_EvtSequence()))return Fun4AllReturnCodes::ABORTRUN;
   ActsPropagator prop(geo);
   for(const auto &s:target.at(eh->get_EvtSequence())){
     const Acts::Vector3 point(s.x,s.y,s.z); // makeVertexSurface takes cm
     const auto surface=prop.makeVertexSurface(point);
     for(const auto &[id,q]:*tr){
       if(!q||q->get_crossing()!=0)continue;
       auto *pv=vm->get(q->get_vertex_id());
       rows<<s.task<<","<<s.slot<<","<<s.seq<<","<<id<<","<<q->get_charge()<<","<<q->get_crossing()
       <<","<<q->get_vertex_id()<<","<<(pv!=nullptr)<<","<<q->get_x()<<","<<q->get_y()<<","<<q->get_z()
       <<","<<q->get_pt()<<","<<q->get_eta()<<","<<q->get_phi()<<",";
       int status=1;
       double path=NAN,pt=NAN,eta=NAN,phi=NAN,x=NAN,y=NAN,z=NAN;
       try {
         auto params=prop.makeTrackParams(q,vm);
         if(params.ok()){
           status=2;
           auto result=prop.propagateTrack(params.value(),surface);
           if(result.ok()){
             const auto &end=result.value().second;
             auto pos=end.position(geo->geometry().getGeoContext());
             auto mom=end.momentum();
             path=result.value().first/Acts::UnitConstants::cm;
             x=pos[0]/Acts::UnitConstants::cm;y=pos[1]/Acts::UnitConstants::cm;z=pos[2]/Acts::UnitConstants::cm;
             pt=std::hypot(mom[0],mom[1]);eta=std::asinh(mom[2]/pt);phi=std::atan2(mom[1],mom[0]);
             status=(std::isfinite(pt+eta+phi+x+y+z+path)&&pt>0)?0:3;
           }
         }
       } catch(const std::exception& e){status=4;std::cerr<<"ACTS_CHECK "<<s.seq<<" "<<id<<" "<<e.what()<<std::endl;}
       rows<<status<<","<<path<<","<<pt<<","<<eta<<","<<phi<<","<<x<<","<<y<<","<<z<<","<<std::hypot(x-s.x,y-s.y)<<","<<(z-s.z)<<"\n";
     }
   }
   rows.flush();return Fun4AllReturnCodes::EVENT_OK;
 }
};
