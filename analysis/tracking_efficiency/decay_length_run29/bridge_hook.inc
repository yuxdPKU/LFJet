{
 const int ib=all_candidates_vspt->FindBin(mother_lorentzvector.Pt())-1;
 if(ib>=0&&ib<15){
   auto& bin=cut[mother->get_pid()][ib]; ++bin[0];
   const int leg1=mother->get_pid()==310?211:(mother->get_pid()==3122?2212:-2212);
   const int leg2=mother->get_pid()==-3122?211:-211;
   bool complete=false, pair=false,same=false,pt20=false,true20=false,si=false;
   for(auto *a:daughters)for(auto*b:daughters){
    if(a->get_pid()!=leg1||b->get_pid()!=leg2||a->get_vtx_id()!=b->get_vtx_id()||!a->get_vtx_id())continue;
    complete=true;
    const bool both=std::hypot(a->get_px(),a->get_py())>=.20&&std::hypot(b->get_px(),b->get_py())>=.20;
    auto first=get_reco_matches_with_silicon_hits(a);
    auto second=get_reco_matches_with_silicon_hits(b);
    for(auto *x:first)for(auto *y:second){
     if(!x||!y||x->get_id()==y->get_id())continue;
     pair=true;
     if(x->get_crossing()!=y->get_crossing()||x->get_crossing()==32767)continue;
     same=true;true20 |= both;
     pt20 |= x->get_pt()>=.20&&y->get_pt()>=.20;
     bool bothI=true;
     for(auto* t:{x,y}){
      bool oneI=false;
      auto *seed=t->get_silicon_seed();
      for(auto it=seed->begin_cluster_keys();it!=seed->end_cluster_keys();++it)if(TrkrDefs::getTrkrId(*it)==TrkrDefs::TrkrId::inttId)oneI=true;
      bothI&=oneI;
     }
     si|=bothI;
    }
   }
   bin[1]+=complete;bin[2]+=pair;bin[3]+=same;bin[4]+=pt20;bin[5]+=true20;bin[6]+=si;
 }
}
