#!/usr/bin/env python3
"""Trace the reference Kshort selection on matched pairs, without changing cuts."""
from pathlib import Path
import math, ROOT,sys,json,tempfile,re
ROOT.gROOT.SetBatch(True)
d=Path(sys.argv[1]).resolve()
prod=next((d/'products').glob('w*'))
def item(k,s='root'):return prod/(k+'_'+prod.name+'.'+s)
tmp=Path(tempfile.mkdtemp(prefix="selection_",dir=d))
ROOT.gInterpreter.ProcessLine('.L '+str(d/'TrkEmbedding/emb/v2l/code/effemb3t.C'))
ROOT.gSystem.RedirectOutput(str(tmp/'verbose.log'),'w')
ROOT.effemb3t(*[str(v) for v in [item('kfp_pipi'),item('kfp_ppi'),item('sidex','txt'),item('pairs'),item('vtxx','txt'),tmp/'diagnostic.root']],1)
ROOT.gInterpreter.ProcessLine("gSystem->RedirectOutput(nullptr);")
cuts=next(s.split(': ',1)[1] for s in (tmp/'verbose.log').read_text().splitlines() if s.startswith('EFFEMB cut K_S0:'))
print('CUTS',cuts)
file=ROOT.TFile.Open(str(item('kfp_pipi')))
tree=file.Get('DecayTree')
allcuts=ROOT.TTreeFormula("cut_all",cuts,tree)
parts=[t.strip() for t in cuts.split('&&') if t.strip()]
individual=[ROOT.TTreeFormula('c'+str(j),t,tree) for j,t in enumerate(parts)]
assert all(x.GetNdim()>0 for x in individual)
rows=[]
for event in tree:
    fail=[s for s,f in zip(parts,individual) if not f.EvalInstance()]
    assert bool(allcuts.EvalInstance())==(not fail)
    data=dict(event=int(event.eventNumber),ids=[int(event.track_1_track_ID),int(event.track_2_track_ID)],sv_dist=round(math.hypot(event.K_S0_x-.75,event.K_S0_y+.15),5),z_pv=round(event.primary_vertex_z,5),y=round(event.K_S0_rapidity,5),failed=fail)
    rows.append(data)
    print('CUT',data)
(d/'selection_check.json').write_text(json.dumps(rows,indent=2))
print('Total selected',sum(not r['failed']for r in rows))
file.Close()
