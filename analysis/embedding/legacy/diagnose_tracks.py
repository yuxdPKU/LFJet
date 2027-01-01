#!/usr/bin/env python3
"""Inspect potential daughter matches. This does not change the reference selection."""
import json, csv, itertools
from pathlib import Path
import math,sys
import ROOT
ROOT.gROOT.SetBatch(True)
for lib in ('libg4dst','libtrack_io','libglobalvertex'):ROOT.gSystem.Load(lib)
ROOT.gInterpreter.Declare("""
#include <ffaobjects/EventHeader.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <iostream>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase/TrkrDefs.h>
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
std::vector<double> diagnoseTracks(TTree *T){
 std::vector<double> res;
 TObject *tr=nullptr,*hd=nullptr,*s=nullptr,*tp=nullptr,*si=nullptr,*pv=nullptr;
 T->SetBranchStatus("*",0);
 T->SetBranchStatus("DST#SVTX#SvtxTrackMap*",1);
 T->SetBranchStatus("DST#EventHeader*",1);
 T->SetBranchAddress("DST#SVTX#SvtxTrackMap",&tr);
 T->SetBranchAddress("DST#EventHeader",&hd);
 for(auto n:{"DST#SVTX#SvtxTrackSeedContainer","DST#SVTX#TpcTrackSeedContainer","DST#SVTX#SiliconTrackSeedContainer","DST#SVTX#SvtxVertexMap"})T->SetBranchStatus(n,1);
 T->SetBranchAddress("DST#SVTX#SvtxTrackSeedContainer",&s);
 T->SetBranchAddress("DST#SVTX#TpcTrackSeedContainer",&tp);
 T->SetBranchAddress("DST#SVTX#SiliconTrackSeedContainer",&si);
 T->SetBranchAddress("DST#SVTX#SvtxVertexMap",&pv);
 for(long long i=0;i<T->GetEntries();i++){
  T->GetEntry(i);
  if(!tr||!hd)return {};
  int seq=((EventHeader*)hd)->get_EvtSequence();
  for(auto &[id,q]:*(SvtxTrackMap*)tr)if(q){
    {
      int m=-1,h=-1,t=-1;double sd=0.05;
      auto S=(TrackSeedContainer*)s;auto TP=(TrackSeedContainer*)tp;auto SI=(TrackSeedContainer*)si;
      auto PV=(SvtxVertexMap*)pv;
      if (S && TP && SI)for(unsigned k=0;k<S->size();k++){
         auto sv=S->get(k);if(!sv)continue;auto tt=TP->get(sv->get_tpc_seed_index());if(!tt||tt->get_charge()!=q->get_charge())continue;
         double dr=std::hypot(std::remainder(tt->get_phi()-q->get_phi(),2.*M_PI),tt->get_eta()-q->get_eta());if(dr>=sd)continue;sd=dr;
         m=h=t=0;
         if(auto ss=SI->get(sv->get_silicon_seed_index()))for(auto key=ss->begin_cluster_keys();key!=ss->end_cluster_keys();++key){
             m+=(TrkrDefs::getTrkrId(*key)==TrkrDefs::mvtxId);h+=(TrkrDefs::getTrkrId(*key)==TrkrDefs::inttId);}
         for(auto key=tt->begin_cluster_keys();key!=tt->end_cluster_keys();++key)t+=(TrkrDefs::getTrkrId(*key)==TrkrDefs::tpcId);
      }

      double xy=999;
      if(PV)for(auto &kv:*PV){
       auto *vtx=kv.second;
       if(vtx&&vtx->get_beam_crossing()==q->get_crossing())
          xy=std::min(xy,double(std::hypot(q->get_x()-vtx->get_x(),q->get_y()-vtx->get_y())));
      }
      res.push_back(seq);res.push_back(id);res.push_back(q->get_charge());res.push_back(q->get_pt());res.push_back(q->get_eta());res.push_back(q->get_phi());res.push_back(q->get_crossing());
      res.push_back(m);res.push_back(h);res.push_back(t);res.push_back(xy);res.push_back(sd);
    }
  }
 }
 T->ResetBranchAddresses();return res;
}
""")
d=Path(sys.argv[1]).resolve()
meta=json.loads((d/'audit.json').read_text())
prod=d/'products'/meta['tag']
files=[]
def tree(key,n="T"):
    p=prod/(key+'_'+prod.name+'.root')
    f=ROOT.TFile.Open(str(p));assert f and not f.IsZombie()
    files.append(f)
    return f.Get(n)

tracks={}
vals=list(ROOT.diagnoseTracks(tree('emb')))
assert len(vals)==12*meta['tracks']
for i in range(0,len(vals),12):
    s,idx,charge,pt,eta,phi,bc,mv,it,tp,xy,sd=vals[i:i+12]
    tracks.setdefault(int(s),{})[int(idx)]=dict(charge=int(charge),pt=pt,eta=eta,phi=phi,bc=int(bc),
        approx_mvtx=int(mv),approx_intt=int(it),approx_tpc=int(tp),xy_to_same_bc_pv=xy,seed_dr=sd)
candidates={}
for key in ('pipi','ppi'):
    if key not in meta:continue
    for row in tree('kfp_'+key,'DecayTree'):
        seq=int(row.eventNumber)
        ids=tuple(sorted(int(getattr(row,'track_'+str(j)+'_track_ID'))for j in (1,2)))
        assert ids[0]!=ids[1] and all(i in tracks[seq] for i in ids)
        candidates.setdefault((seq,key),set()).add(ids)
evs=list(csv.DictReader(open(d/'events.csv')))
summary=[]
for lane in ('0','x'):
    side=(prod/('side'+lane+'_'+prod.name+'.txt')).read_text().splitlines()
    assert len(side)==len(evs)
    for event,line in zip(evs,side):
        if not int(event['fid_'+lane]) or not int(event['valid_'+lane]):continue
        tr=list(map(float,line.split()))
        seq=int(event['seq']);bc=0 if lane=='0' else int(event['xing'])
        links=[]
        for off in (15,19):
            pid,x,y,z=tr[off:off+4];p=math.hypot(x,y);e=math.asinh(z/p);phi=math.atan2(y,x)
            match={i:v for i,v in tracks.get(seq,{}).items() if v['charge']*pid>0 and abs(v['pt']/p-1)<.15 and abs(v['eta']-e)<.03 and abs(math.remainder(v['phi']-phi,2*math.pi))<.03}
            links.append(match)
        pairs=[tuple(sorted(ab)) for ab in itertools.product(*links) if ab[0]!=ab[1]]
        same_bc=[p for p in pairs if all(tracks[seq][i]['bc']==bc for i in p)]
        kfp=candidates.get((seq,'pipi' if tr[1]==310 else 'ppi'),set())
        summary.append(dict(seq=seq,lane=lane,bc=bc,pt=event['pt_'+lane],lxy=tr[13],links=links,
            legs=sum(bool(x) for x in links),distinct_pairs=pairs,pairs_at_target_bc=same_bc,kfp_pairs=sorted(set(pairs)&kfp)))
(d/'daughter_diagnostics.json').write_text(json.dumps(summary,indent=2))
for lane in ['0','x']:
    rows=[e for e in summary if e['lane']==lane]
    assert len(rows)==meta[lane]['den_vtx']
    print(lane,'valid and fiducial',len(rows),'0/1/2 legs',[sum(z['legs']==i for z in rows)for i in (0,1,2)],'pair at BC',sum(bool(r['pairs_at_target_bc']) for r in rows),'KFP pair',sum(bool(r['kfp_pairs']) for r in rows))
for row in summary:
    if row['distinct_pairs']:print('pair details',row)
for f in files:f.Close()
