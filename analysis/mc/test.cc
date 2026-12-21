#include "analysis.h"
#include <cassert>
#include <iostream>

using namespace lfmc;
int main()
{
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
  const Cuts jet5{7,14,24,15,0};
  Counts n;
  analyze(n,ev,{0,7,14,15,0});
  assert(n["Q,kept"]==0);
  analyze(n,ev,jet5);
  assert(n["Q,kept"]==1 && n["Q,KFP_matched"]==1 && n["Q,selected_OS"]==2);
  for (auto k : {"T","A","M","K","F","R","Same"})
    assert(n[string("B,Lambda,JC,pt5_10,1,")+k]==1);
  assert(n["B,Kshort,JC,pt5_inf,1,R"]==0);
  // Removing either quality requirement must affect K, never M.
  for (int cut = 0; cut < 4; ++cut)
  {
    Event bad = ev;
    if (cut==0) bad.links[-3].back().bc0=false;
    if (cut==1) bad.links[-4].back().silicon=false;
    if (cut==2) bad.candidates[0].bc0=false;
    if (cut==3) bad.candidates[0].silicon=false;
    Counts rejected;
    analyze(rejected,bad,jet5);
    assert(rejected.at("B,Lambda,JC,pt5_inf,1,M")==1);
    assert(rejected.count("B,Lambda,JC,pt5_inf,1,K")==0);
    assert(rejected.count("B,Lambda,JC,pt5_inf,1,F")==0);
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
  analyze(moved,ev,jet5);
  assert(moved["Q,clone_or_shared_track"]==1);
  assert(moved["B,Lambda,JC,pt5_inf,1,F"]==1 && moved["B,Lambda,JC,pt5_inf,1,K"]==0);
  assert(moved["B,Lambda,JC,pt5_inf,1,Same"]==0);
  assert(moved["B,Lambda,PC+,pt5_inf,2,R"]==1 && moved["B,Lambda,PC,pt5_inf,2,R"]==1);
  assert(locate(reference(ev.truth_jets),1,0,-TMath::PiOver2()).region=="PC-");
  assert(locate(reference(ev.truth_jets),1,0,0.4).region!="JC");
  assert(locate(lambda_ks_jet::Jet{8,0,3.13f},1,0,-3.13).region=="JC");
  ev.truth_jets.push_back({10,6,0,float(TMath::PiOver2()),6});
  assert(!reference(ev.truth_jets));
  ev.truth_jets[0].pt=14;
  Counts high;
  analyze(high,ev,jet5);
  assert(high["Q,kept"]==0 && high["Q,above_slice"]==1);
  ev.links[-4].pop_back();
  assert(track_pairs(m,ev,15).pairs.empty());
  ev.links[-3].clear();
  assert(track_pairs(m,ev,15).covered);
  ev.links.erase(-3);
  assert(!track_pairs(m,ev,15).covered);
  std::cout << "PASS selection, association, feed-down, migration and slice tests\n";
}
