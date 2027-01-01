#!/usr/bin/env python3
"""Build isolated copies of LFJet's raw-data macro with BC0 tracking embedding."""
import json,sys,os,math,csv,subprocess,hashlib,shutil
from pathlib import Path
from launch import base,launch
from plan import up,ref
from check_truth import check

def header():
    # Reuse the upstream hit merger and time-window update verbatim.
    m=(up/'emb/emb3/EmbMerge3.h').read_text().splitlines()
    assert 'm_n - m_intmem' in m[82] and 'm_tpcshift' in m[65]
    return '\n'.join(m[10:70])+r"""
  struct Target { int slot,entry; unsigned long long bco; };
  std::map<int,Target> targets;
  std::set<int> seen;
  TFile* simulation=nullptr;
  TTree* hits=nullptr;
  TObject *source=nullptr;
  bool dry=false;
  std::ofstream log;
  int prepare(PHCompositeNode* top){
    const auto bad=Fun4AllReturnCodes::ABORTRUN;
    if(m_n==0){
      std::ifstream input("hosts.dat");
      int slot,entry,seq;
      unsigned long long bco;
      while(input>>slot>>entry>>seq>>bco) targets.emplace(seq,Target{slot,entry,bco});
      if(targets.size()!=18||m_x0.size()!=18||m_tpcdead.size()!=21138||m_intmem!=30)return bad;
      dry=getenv("LFJET_BASELINE")!=nullptr;
      log.open("merge.csv");
      log<<"seq,entry,slot,bco,intt_dead,mvtx,intt,tpc,other,overlap,tpc_masked,intt_masked,mask_keys\n";
      if(!dry){
        TDirectory::TContext context;
        simulation=TFile::Open("../sim.root","READ");
        if(!simulation||simulation->IsZombie()||simulation->TestBit(TFile::kRecovered))return bad;
        hits=simulation->Get<TTree>("T");
        if(!hits||hits->GetEntries()!=18)return bad;
        hits->SetBranchStatus("*",0);
        hits->SetBranchStatus("DST#TRKR#TRKR_HITSET*",1);
        if(hits->SetBranchAddress("DST#TRKR#TRKR_HITSET",&source)<0)return bad;
      }
    }
    auto* dh=findNode::getClass<TrkrHitSetContainer>(top,"TRKR_HITSET");
    auto* eh=findNode::getClass<EventHeader>(top,"EventHeader");
    if(!dh||!eh||eh->get_RunNumber()!=79516)return bad;
    m_seq=eh->get_EvtSequence();
    ++m_n;
""" +'\n'.join(m[81:85])+r"""
    auto target=targets.find(m_seq);
    if(target==targets.end())return Fun4AllReturnCodes::ABORTEVENT;
    auto *gl=findNode::getClass<Gl1Packet>(top,"GL1RAWHIT");
    if(!gl||gl->getBCO()!=target->second.bco||target->second.entry!=m_n-1||
       !m_x0.count(m_seq)||!seen.insert(m_seq).second){
      std::cerr<<"JET_EMBED invalid corresponding event "<<m_n-1<<" "<<m_seq<<std::endl;
      return bad;
    }
    m_isim=target->second.slot;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int process_event(PHCompositeNode* top) override {
    auto *dh=findNode::getClass<TrkrHitSetContainer>(top,"TRKR_HITSET");
    auto *eh=findNode::getClass<EventHeader>(top,"EventHeader");
    if(!eh||eh->get_EvtSequence()!=m_seq||!dh)return Fun4AllReturnCodes::ABORTRUN;
    int add[4]={0},ovl=0; long mt=m_ntpcmask,mi=m_nintmask;
    if(!dry){
      if(hits->GetEntry(m_isim)<=0)return Fun4AllReturnCodes::ABORTRUN;
      auto* sh=dynamic_cast<TrkrHitSetContainer*>(source);
      if(!sh)return Fun4AllReturnCodes::ABORTRUN;
      merge(sh,dh,0,0,add,ovl);
    }
    m_c=m_ms=0;m_t->Fill();
    log<<m_seq<<","<<m_n-1<<","<<m_isim<<","<<targets.at(m_seq).bco<<","<<m_inttdead.size();
    for(auto n:add)log<<","<<n;
    log<<","<<ovl<<","<<m_ntpcmask-mt<<","<<m_nintmask-mi<<",";
    for(auto key:m_inttdead)log<<key<<"|";
    log<<std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
""" +'\n'.join(m[89:])+r"""
class JetGate : public SubsysReco {
  EmbMerge3* merger;
 public:
  JetGate(EmbMerge3* e):SubsysReco("JetGate"),merger(e){}
  int process_event(PHCompositeNode* top) override {return merger->prepare(top);}
};
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeed.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/GlobalVertex.h>
#include <iomanip>
class JetTracks : public SubsysReco {
 std::ofstream rows,evt;
 public:
 JetTracks():SubsysReco("JetTracks"),rows("tracks.csv"),evt("tracked.csv"){
  rows<<"event,id,charge,pt,eta,phi,bc,mvtx,intt,tpc\n"<<std::setprecision(12);
  evt<<"event,tracks\n";
 }
 int process_event(PHCompositeNode *top) override {
  auto *eh=findNode::getClass<EventHeader>(top,"EventHeader");
  auto *tr=findNode::getClass<SvtxTrackMap>(top,"SvtxTrackMap");
  auto *sils=findNode::getClass<TrackSeedContainer>(top,"SiliconTrackSeedContainer");
  auto *tpcs=findNode::getClass<TrackSeedContainer>(top,"TpcTrackSeedContainer");
  if(!eh||!tr||!sils||!tpcs)return Fun4AllReturnCodes::ABORTRUN;
  evt<<eh->get_EvtSequence()<<","<<tr->size()<<std::endl;
  for (const auto &[id,q]:*tr){
    if(!q)continue;
    auto *si=q->get_silicon_seed();auto *tp=q->get_tpc_seed();
    if(!si&&q->get_silicon_seed_id()<sils->size())si=sils->get(q->get_silicon_seed_id());
    if(!tp&&q->get_tpc_seed_id()<tpcs->size())tp=tpcs->get(q->get_tpc_seed_id());
    int nm=0,ni=0,nt=0;
    for(auto *seed:{si,tp})if(seed)for(auto it=seed->begin_cluster_keys();it!=seed->end_cluster_keys();++it){
      auto det=TrkrDefs::getTrkrId(*it);
      nm+=det==TrkrDefs::mvtxId; ni+=det==TrkrDefs::inttId;nt+=det==TrkrDefs::tpcId;
    }
    rows<<eh->get_EvtSequence()<<","<<id<<","<<q->get_charge()<<","<<q->get_pt()<<","<<q->get_eta()<<","<<q->get_phi()<<","<<q->get_crossing()<<","<<nm<<","<<ni<<","<<nt<<"\n";
  }
  rows.flush();return Fun4AllReturnCodes::EVENT_OK;
 }
};
class JetPV : public SubsysReco {
 std::ofstream events;
 public:
 JetPV():SubsysReco("JetPV"),events("selected_pv.csv"){events<<"event,z\n"<<std::setprecision(12);}
 int process_event(PHCompositeNode* top) override {
  auto *h=findNode::getClass<EventHeader>(top,"EventHeader");
  auto *v=findNode::getClass<GlobalVertexMap>(top,"GlobalVertexMap");
  if(!h||!v||v->empty())return Fun4AllReturnCodes::ABORTRUN;
  events<<h->get_EvtSequence()<<","<<v->begin()->second->get_z()<<std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
 }
};
"""
def build(root,stage,tasks):
    check(root)
    assert subprocess.check_output(['git','-C',up,'rev-parse','HEAD'],text=True).strip()==ref
    assert not subprocess.check_output(['git','-C',up,'status','--porcelain','--','.'])
    common=root/'common'
    metadata=json.loads((common/'sync.json').read_text())
    files=json.loads((common/'metadata.json').read_text())['files']
    for fn,sha in files.items():assert hashlib.sha256((common/fn).read_bytes()).hexdigest()==sha
    for fn in ['Fun4All_LF_jet_seed.C','KFParticle_selections.C','runHFreco_seed.sh']:
        assert hashlib.sha256((base.parents[2]/'macro'/fn).read_bytes()).hexdigest()==metadata['input']['sha'][fn]
    hosts=list(csv.DictReader((common/'hosts_79516_00000.csv').open()))
    mac=base.parents[2]/'macro'
    src=(mac/'Fun4All_LF_jet_seed.C').read_text()
    def patch(old,new):
        nonlocal src
        assert src.count(old)==1,old
        src=src.replace(old,new)
    patch('void Fun4All_LF_jet_seed(', '#include "JetMerge.h"\nvoid Fun4All_LF_jet_seed(')
    patch('!inGroup(seeds->GetFileList(), "DST_TRKR_SEED_")','!inGroup(seeds->GetFileList(), "DST_COMBINED_")')
    patch('if (DoUnpacking)','auto *mergeBC0=new EmbMerge3("pairs.root");\n    if (DoUnpacking)')
    patch('std::ostringstream ebdcname;', 'se->registerSubsystem(new JetGate(mergeBC0));\n        std::ostringstream ebdcname;')
    patch('Micromegas_HitUnpacking();','Micromegas_HitUnpacking();\n        se->registerSubsystem(mergeBC0);')
    patch('Tracking_Reco_Vertex_run2pp("TRKR_CLUSTER_SEED");','Tracking_Reco_Vertex_run2pp("TRKR_CLUSTER_SEED");\n        se->registerSubsystem(new JetTracks());')
    patch('register_lfjet_vertex(vertexQAFile);','register_lfjet_vertex(vertexQAFile);\n            se->registerSubsystem(new JetPV());')
    # Keep MBD, calo input and the LFJet vertex. Freeze the original calibrated jet axis.
    src=src[:src.index("        if (run_ee_reco)",src.index("new JetPV"))]+"""
        run_jet_reco=false;
        run_pipi_likesign_reco=false;
        run_ppi_likesign_reco=false;
    }
""" +src[src.index("    output_dir = outDir;"):]
    cmd=(mac/'runHFreco_seed.sh').read_text().split("if (( $#")[0].replace("-n new ","-n new.13 ")
    for task in tasks:
        assert task in json.loads((root/'tasks.json').read_text())+['DATA']
        d=root/task/stage;d.mkdir(parents=True)
        (d/'JetMerge.h').write_text(header())
        (d/'Fun4All_LF_jet_seed.C').write_text(src)
        shutil.copy(mac/'KFParticle_selections.C',d)
        with (d/'hosts.dat').open("w") as f:
            for i,h in enumerate(hosts):print(i,h["combined_entry"],h["event"],h["bco"],file=f)
        dest=root/task/(stage+".sh")
        assert not dest.exists()
        dest.write_text(cmd+f"""
set -e
cd "{stage}"
[[ "$OFFLINE_MAIN" == */new.13 ]] || exit 2
unset LFJET_BASELINE EMBXINGFILE
{'export LFJET_BASELINE=1' if task=='DATA' else 'test -s ../sim.root'}
export EMBTPCDEAD="$PWD/../../common/tpcdead_79516.txt" EMBTPCSHIFT=7 EMBINTTMEM=30 EMBTPCPED=74.4
export EMBX0FILE="$PWD/../../common/bc0_slots.txt"
root.exe -l -b -q 'Fun4All_LF_jet_seed.C(998,"{metadata["combined"]}","./",false,true,0,false,"pv.root")' >reco.log 2>&1
grep -q 'TPC dead pads 21138' reco.log
grep -q 'Fun4All run status 0' reco.log
grep -q 'Finished' reco.log
test "$(wc -l < merge.csv)" -eq 19
test -s tracks.csv
touch ../{stage}.ok
""")
if __name__=='__main__':
    os.umask(0o077)
    root=Path(sys.argv[1]).resolve()
    stage=sys.argv[2];tasks=sys.argv[3:]
    assert stage.isidentifier() and root.parent==(base/'out').resolve()
    build(root,stage,tasks)
    launch(root,stage,tasks)
