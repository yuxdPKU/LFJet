#include "analysis.h"
#include <cassert>
#include <iostream>

using namespace lfmc;
int main()
{
  for (int pdg : {310,3122,-3122}) {
    const double low = pdg==310 ? 0.40 : 1.09, high=pdg==310 ? .60 : 1.14;
    for (double m : {low-1.e-5,low,low+1.e-5,high-1.e-5,high,high+1.e-5}) {
      const float stored = float(m);
      assert((fit_mass_bin(pdg,stored)>=0)==(stored>=low && stored<high));
    }
  }
  {
    using namespace lambda_ks_jet;
    std::vector<Jet> jets{{23,1.3,0},{9,.92,0},{7,.3,0}};
    std::size_t k=99;
    auto lead=pc_reference_jet(jets,.4,.4,&k);
    assert(!lead);
    lead=pc_reference_jet({{8,.7f,0}},.4,.4); assert(lead);
    assert(!pc_reference_jet({{8,.701f,0}},.4,.4));
    assert(!pc_reference_jet({{11,1.1f,0},{9,-1.1f,0}},.4,.4));
    assert(!pc_reference_jet({{11,1.099f,0}},.4,.4));
    assert(!pc_reference_jet({{10,.95,0},{7,.9,float(TMath::PiOver2())}},.4,.4));
    assert(std::abs(visible_cone_fraction(1.1,.4)-.5)<1e-8);
    assert(std::abs(visible_cone_fraction(.7,.4)-1)<1e-8);
    float dr;
    assert(cone(lead,1.101,0,dr)==Outside && cone(lead,1.09,0,dr)==JC);
    assert(cone(lead,.7,TMath::PiOver2(),dr)==PCplus);
    Event foreign;
    foreign.truth_jets={{25,21,1.2,0,21},{8,6,.99,0,6}};
    auto e=match_event(foreign,0,15);
    assert(e.event.lead_truth_pt==21 && !e.event.truth_ref);
  }
  Event ev;
  ev.truth_jets={{10,7,0,0,7}};
  ev.reco_jets={{12,10,0,0,8}};
  ev.has_reco_jets = true;
  ev.mothers.push_back({7,3122,0,0,7,1,1,0,0,1.6,
                       {{-3,-211,.3,0,0,.33},{-4,2212,.7,0,0,1.2}}});
  ev.links[-3]={{1,15,true,true},{0,47,true,true}};
  ev.links[-4]={{0,49,true,true},{2,48,true,true}};
  ev.candidates.push_back({3122,{2,0},{2212,-211},true,true,1,0,0,1.115});
  ev.candidates.push_back({310,{2,0},{211,-211},true,true,1,0,0,.497});
  ev.mothers[0].production_z=0.;
  for (auto &c:ev.candidates) c.primary_vertex_z=0.;
  const Cuts window{7,14,-1,15,0};
  Counts n;
  analyze(n,ev,{0,7,14,15,0});
  assert(n["Q,kept"]==0);
  analyze(n,ev,window);
  assert(n["Q,kept"]==1 && n["Q,KFP_matched"]==1 && n["Q,selected_OS"]==2);
  for (auto k : {"T","A","M","K","F","R","Same"})
    assert(n[string("B,Lambda,JC,pt5_10,1,")+k]==1);
  assert(n["B,Kshort,JC,pt5_inf,1,R"]==0);
  assert(n.at("E,eta,Lambda,JC,pt5_inf,5,S0")==1);
  assert(n.at("E,pt,Lambda,JC,pt5_inf,1,S")==1);
  assert(!n.count("E,pt,Lambda,OutsideJC,pt5_inf,1,T"));
  {
    auto pc=ev;
    auto& p=pc.mothers[0];
    p.px=0; p.py=1;
    Counts outside;
    analyze(outside,pc,window);
    assert(outside.at("E,pt,Lambda,OutsideJC,pt5_inf,1,T")==1);
    assert(outside.at("E,eta,Lambda,PC+,pt5_inf,5,T")==1);
    assert(!outside.count("E,eta,Lambda,JC,pt5_inf,5,T"));
    pc.truth_jets[0].eta=.71f;
    Counts noaxis;
    analyze(noaxis,pc,window);
    assert(!noaxis.count("E,pt,Lambda,OutsideJC,pt5_inf,1,T"));
    assert(noaxis.at("E,pt,Lambda,Inclusive,all,1,T")==1);
    pc.truth_jets[0].eta=0;
    p.pz=std::sinh(1.101);
    Counts feedin;
    analyze(feedin,pc,window);
    assert(feedin.at("E,pt,Lambda,Inclusive,all,1,T")==1);
    assert(feedin.at("B,Lambda,Inclusive,all,1,T")==1);
    assert(!feedin.count("B,Lambda,Inclusive,all,1,A"));
    assert(!feedin.count("B,Lambda,Inclusive,all,1,Pair"));
    assert(!feedin.count("E,eta,Lambda,Inclusive,all,10,T"));
    assert(feedin.at("E,pt,Lambda,OutsideJC,pt5_inf,1,T")==1);
    assert(!feedin.count("B,Lambda,JC,pt5_inf,1,T"));
    assert(feedin.at("B,Lambda,JC,pt5_inf,1,R")==1);
    pc.candidates[0].eta=1.101f;
    Counts outeta;
    analyze(outeta,pc,window);
    assert(!outeta.count("B,Lambda,JC,pt5_inf,1,R"));
    assert(!inclusive(1.0,+1.1) && !inclusive(1.0,-1.1));
  }
  for (double sign : {-1.,1.}) {
    Event at=ev;
    at.mothers[0].production_z=sign*10.;
    at.candidates[0].primary_vertex_z=sign*10.;
    Counts boundary;
    analyze(boundary,at,window);
    assert(boundary.at("B,Lambda,JC,pt5_inf,1,F")==1);
    at.mothers[0].production_z=sign*10.01;
    Counts feed;
    analyze(feed,at,window);
    assert(!feed.count("B,Lambda,Inclusive,all,1,T"));
    assert(feed.at("B,Lambda,JC,pt5_inf,1,R_z_feed_in")==1);
    assert(feed.at("B,Lambda,Inclusive,all,1,R")==1);
    assert(feed.at("D,Lambda,Primary,out,none,-1,JC,pt5_10,1")==1);
    at.mothers[0].production_z=sign*9.99;
    auto& c=at.candidates.front();
    for(float z : {float(sign*10.01),float(missing_z)}) {
      c.primary_vertex_z=z;
      Counts lost;
      analyze(lost,at,window);
      for(auto k:{"T","A","M"})assert(lost.at(string("B,Lambda,JC,pt5_inf,1,")+k)==1);
      for(auto k:{"K","F","R"})assert(!lost.count(string("B,Lambda,JC,pt5_inf,1,")+k));
      assert(lost.at("Q,selected_OS")==1); // The unrelated pion pair remains in raw mass spectra.
    }
    auto alternative=ev.candidates[0];
    at.candidates.push_back(alternative);
    Counts rescued;
    analyze(rescued,at,window);
    assert(rescued.at("B,Lambda,Inclusive,all,1,F")==1);
    at.candidates.clear();
    Counts none;
    analyze(none,at,window);
    assert(none.at("B,Lambda,Inclusive,all,1,M")==1);
  }
  // Removing either quality requirement must affect K, never M.
  for (int cut = 0; cut < 4; ++cut)
  {
    Event bad = ev;
    if (cut==0) bad.links[-3].back().bc0=false;
    if (cut==1) bad.links[-4].back().silicon=false;
    if (cut==2) bad.candidates[0].bc0=false;
    if (cut==3) bad.candidates[0].silicon=false;
    Counts rejected;
    analyze(rejected,bad,window);
    assert(rejected.at("B,Lambda,JC,pt5_inf,1,M")==1);
    assert(rejected.count("B,Lambda,JC,pt5_inf,1,K")==0);
    assert(rejected.count("B,Lambda,JC,pt5_inf,1,F")==0);
  }
  {
    auto bad=ev; bad.candidates[0].mass=1.085f;
    Counts masscut;
    analyze(masscut,bad,window);
    assert(masscut.at("B,Lambda,JC,pt5_inf,1,M")==1);
    assert(!masscut.count("B,Lambda,JC,pt5_inf,1,K"));
  }
  auto &m=ev.mothers.front();
  assert(origin(m)=="Primary");
  m.xi_origin=2;
  assert(origin(m)=="XiCharged");
  m.primary_id=10; m.xi_origin=3;
  assert(origin(m)=="Unknown");
  m.xi_root=true;
  assert(origin(m)=="XiNeutral");
  m.primary_id=7; m.xi_origin=1;
  auto k=m; k.pdg=310; k.id=-7; k.parent_id=7; k.parent_pdg=-311;
  assert(origin(k)=="Primary");
  k.parent_pdg=130;
  assert(origin(k)=="Other");

  ev.candidates[0].phi=TMath::PiOver2();
  ev.candidates[0].pt=1.2;
  ev.candidates.push_back(ev.candidates.front());
  m.d[0].pz=1.9;
  Counts moved;
  analyze(moved,ev,window);
  assert(moved["Q,clone_or_shared_track"]==1);
  // Even with a forward daughter the mother must count in A, Pair and F.
  for (const std::string prefix:{"B,Lambda,JC,pt5_inf,1,","E,pt,Lambda,JC,pt5_inf,1,"}) {
    assert(moved.at(prefix+"Pair")==1 && moved.at(prefix+"F")==1);
    assert(moved.at(prefix+"A")==1 && moved.at(prefix+"M")==1 && moved.at(prefix+"K")==1);
  }
  assert(moved["B,Lambda,JC,pt5_inf,1,F"]==1 && moved["B,Lambda,JC,pt5_inf,1,K"]==1);
  assert(moved["B,Lambda,JC,pt5_inf,1,Same"]==0);
  assert(moved["B,Lambda,PC+,pt5_inf,2,R"]==1 && moved["B,Lambda,PC,pt5_inf,2,R"]==1);
  assert(locate(reference(ev.truth_jets),1,0,-TMath::PiOver2()).region=="PC-");
  assert(locate(reference(ev.truth_jets),1,0,0.4).region!="JC");
  assert(locate(lambda_ks_jet::Jet{8,0,3.13f},1,0,-3.13).region=="JC");
  ev.truth_jets.push_back({10,6,0,float(TMath::PiOver2()),6});
  assert(!reference(ev.truth_jets));
  ev.truth_jets[0].pt=14;
  Counts high;
  analyze(high,ev,window);
  assert(high["Q,kept"]==0 && high["Q,above_slice"]==1);
  ev.links[-4].pop_back();
  assert(track_pairs(m,ev,15).pairs.empty());
  ev.links[-3].clear();
  assert(track_pairs(m,ev,15).covered);
  ev.links.erase(-3);
  assert(!track_pairs(m,ev,15).covered);
  std::cout << "PASS selection, association, feed-down, migration and slice tests\n";
}
