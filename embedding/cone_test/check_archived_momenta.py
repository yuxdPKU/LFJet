#!/usr/bin/env python3
"""Check the historical candidate and track reference points on the same 600 hosts."""
import ROOT as R
from pathlib import Path
import math,csv,statistics,json,collections,os,sys
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
for lib in ("libg4dst","libtrack_io"):R.gSystem.Load(lib)
root=Path(__file__).resolve().parent.parent
up=root.parent.parent/"MyFork/analysis/TrkEmbedding"
archive=Path("/sphenix/tg/tg01/hf/yezhenyu/Hadronization/SIM/pp/analysis/LightFlavorRatios/hermes_tmp/emb/out")
macro=(root/"out/kfp_replay_vcus7k_v/effemb3t.C").read_text()
assert R.gInterpreter.Declare("""
#include <ffaobjects/EventHeader.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include "CUTS"
std::string archivedCut(int s){
  PT_ASSIGN
  VARIABLES
  CUTS_ASSIGN
  std::string r=generate_selection_cutstring(cs[s],vars4);
  std::string q="track_1_bunch_crossing>0 && track_1_bunch_crossing<360 && track_2_bunch_crossing>0 && track_2_bunch_crossing<360 && ";
  auto pos=r.find(q);
  if(pos!=std::string::npos)r.erase(pos,q.size());
  return r;
}
std::vector<double> originalTracks(TTree *t){
 TObject* hdr=nullptr;TObject* map=nullptr;
 t->SetBranchStatus("*",0);
 t->SetBranchStatus("DST#EventHeader*",1);
 t->SetBranchStatus("DST#SVTX#SvtxTrackMap*",1);
 t->SetBranchAddress("DST#EventHeader",&hdr);t->SetBranchAddress("DST#SVTX#SvtxTrackMap",&map);
 std::vector<double> v;
 for(long long i=0;i<t->GetEntries();++i){
  t->GetEntry(i);if(!hdr||!map)throw std::runtime_error("missing nodes");
  for(const auto& [k,s]:*(SvtxTrackMap*)map)if(s){
    v.push_back(((EventHeader*)hdr)->get_EvtSequence());v.push_back(k);v.push_back(s->get_charge());v.push_back(s->get_pt());v.push_back(s->get_eta());v.push_back(s->get_phi());
  }
 }
 t->ResetBranchAddresses();return v;
}
""".replace('"CUTS"','"'+str(up/'config/cuts.h')+'"')
    .replace("PT_ASSIGN",next(z for z in macro.splitlines() if z.startswith('static const HistogramInfo PTW')))
    .replace("VARIABLES",next(z for z in macro.splitlines() if 'const std::vector<HistogramInfo> vars4' in z))
    .replace("CUTS_ASSIGN",next(z for z in macro.splitlines() if 'const CutSettings cs' in z)))
def file(tag,kind,truth=False,ext="root"):
    return str(archive/("v2l_79516" if truth else "v2lm_79516")/tag/(kind+"_"+tag+"."+ext))
def phi(x):return math.atan2(math.sin(x),math.cos(x))
def residual(a,b):return [abs(a[1]/b[1]-1),abs(a[2]-b[2]),abs(phi(a[3]-b[3]))]
def good(a,b):
    z=residual(a,b)
    return a[0]==b[0] and z[0]<.15 and z[1]<.03 and z[2]<.03
results=[]
for idx,tag in enumerate(['wK79516_s00000_c0','wL79516_s00000_c1','wA79516_s00000_c2']):
    f=R.TFile.Open(file(tag,'emb'));tr=R.originalTracks(f.Get("T"))
    tracks={(int(tr[j]),int(tr[j+1])):tuple(tr[j+2:j+6]) for j in range(0,len(tr),6)}
    f.Close()
    f=R.TFile.Open(file(tag,"pairs"))
    pairs={int(x.seq):int(x.isim) for x in f.Get("pairs")}
    f.Close();assert len(pairs)==200
    for version in ("u",""):
        channel='pipi' if idx==0 else 'ppi'
        g=R.TFile.Open(file(tag,"kfp"+version+"_"+channel))
        tree=g.Get('DecayTree');cut=R.TTreeFormula("c",str(R.archivedCut(idx)),tree)
        assert cut.GetNdim()>0
        candidates=collections.defaultdict(list)
        for v in tree:
            if not cut.EvalInstance():continue
            seq=int(v.eventNumber)
            def leg(j):
                def value(x):return tree.GetBranch("track_"+str(j)+"_"+x).GetListOfLeaves().At(0).GetValue()
                return int(value('track_ID')),tuple(value(x)for x in ['charge','pT','pseudorapidity','phi'])
            candidates[seq].append([leg(1),leg(2)])
        del cut;g.Close()
        for lane in ['0','x']:
            side=[list(map(float,z.split()))for z in Path(file(tag,'side'+lane,True,'txt')).read_text().splitlines()]
            nden=0;nref=0;nraw=0;common=0;ndifferent=0
            for seq,i in pairs.items():
                z=side[i]
                pt=math.hypot(*z[6:8])
                if not z[2] or abs(z[5])>10 or not .3<=pt<=6 or abs(math.asinh(z[8]/pt))>1 or abs(math.asinh(z[8]/math.hypot(pt,.497611 if idx==0 else 1.115683)))>.5:continue
                nden+=1
                truth={}
                for j in [15,19]:
                    pdg,x,y,u=z[j:j+4];q=1 if pdg>0 else -1
                    truth[q]=(q,math.hypot(x,y),math.asinh(u/math.hypot(x,y)),math.atan2(y,x))
                fmatch=rmatch=overlap=diff=False
                for labs in candidates[seq]:
                    assert all((seq,tid)in tracks for tid,_ in labs)
                    kf=all(good(a,truth[a[0]]) for tid,a in labs)
                    reco=all(good(tracks[seq,tid],truth[a[0]])for tid,a in labs)
                    if kf and any(abs(phi(tracks[seq,tid][3]-a[3]))>1e-5 for tid,a in labs):diff=True
                    fmatch|=kf;rmatch|=reco;overlap|=kf and reco
                nref+=fmatch;nraw+=rmatch;common+=overlap;ndifferent+=diff
            f=R.TFile.Open(file(tag,"eff3t"+lane+version));suffix=['K_S0','Lambda0','Lambda0bar'][idx]+"_vspT_vtx"
            want=[int(f.Get(y+"_"+suffix).GetEntries())for y in ["den","num"]]
            f.Close()
            print(tag,version or 'default',lane,'stored',want,'ref',nden,nref,'raw',nraw,'same',common,'different phi',ndifferent,flush=True)
            assert [nden,nref]==want
            results.append(dict(tag=tag,variant=version or 'default',lane=lane,den=nden,num_kfp=nref,num_track_if_substituted=nraw,common=common,phi_diff=ndifferent))
Path(sys.argv[1]).write_text(json.dumps(results,indent=2))
