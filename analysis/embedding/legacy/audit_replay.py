#!/usr/bin/env python3
"""Recount archived generated parents, vertex coverage and event keys independently."""
from pathlib import Path
from collections import Counter
import json,sys,math
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libg4dst")
from replay_reference import parent
p=Path(sys.argv[1]).resolve()
out=[]
for r in json.loads((p/'comparison.json').read_text()):
    tag,lane=r['tag'],r['lane']
    f=ROOT.TFile.Open(r['inputs'][3])
    pairs=[(int(a.seq),int(a.isim),int(a.xing))for a in f.Get('pairs')];f.Close()
    assert len({x for x,i,c in pairs})==len(pairs)==len({i for x,i,c in pairs})
    vtx={int(line[1]):line for line in (s.split() for s in Path(r['inputs'][4]).read_text().splitlines())}
    probes={int(line[0]):list(map(float,line)) for line in (s.split() for s in Path(r['inputs'][2]).read_text().splitlines())}
    events=set();valid=set();fid=set();fidv=set()
    for seq,i,c in pairs:
        events.add(seq)
        ok=int(vtx[seq][-1]);a=probes[i];assert ok==int(a[2])
        if lane=='x' and ok:assert c==int(vtx[seq][5])
        assert int(vtx[seq][0])==int(tag[-1])*200+i
        if ok:
            valid.add(seq)
            assert max(abs(a[3+j]-float(vtx[seq][j+2]))for j in range(3))<1e-4
        m=.497611 if a[1]==310 else 1.115683
        pt=math.hypot(a[6],a[7])
        if abs(a[5])<=10 and .3<=pt<=6 and abs(math.asinh(a[8]/pt))<=1 and abs(math.asinh(a[8]/math.hypot(pt,m)))<=.5:
            fid.add(seq)
            if ok:fidv.add(seq)
    stats={key.split('_')[0]+('_vtx' if key.endswith('_vtx') else ''):int(m) for key,n,m in r['counts'] if '_vspT' in key}
    assert stats['den']==len(fid) and stats['den_vtx']==len(fidv)
    kfp=set()
    for fpath in r['inputs'][:2]:
        g=ROOT.TFile.Open(fpath);tree=g.Get('DecayTree')
        tree.SetBranchStatus('*',0);tree.SetBranchStatus('eventNumber',1)
        kfp.update(int(row.eventNumber)for row in tree)
        g.Close()
    result=dict(tag=tag,lane=lane,slots=len(pairs),targets=len(valid),fiducial=len(fid),fiducial_targets=len(fidv),placeholder_fid=len(fid-fidv),num=stats['num'],num_vtx=stats['num_vtx'],kfp_events=len(kfp),kfp_missing_in_pairs=sorted(kfp-events))
    print(tag,lane,len(pairs),len(valid),len(fid),len(fidv),stats['num'],stats['num_vtx'],len(kfp),len(kfp-events))
    out.append(result)
(p/'vertex_audit.json').write_text(json.dumps(out,indent=2))
