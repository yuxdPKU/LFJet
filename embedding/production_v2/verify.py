"""Verify the run design and all cone masks without running Geant4."""
import tempfile,os,math,json,random,collections
from pathlib import Path as P
import plan
D,pro=plan.design()
assert len(D)==94 and sum(len(x['excluded']) for x in D.values())==1280
masks={k[1:]for a in D.values()for s in a['strata']for k in s['codes']}
with tempfile.TemporaryDirectory() as t:
 os.environ['T20_SCRATCH']=t
 cfg=dict(run=79516,pads=20564,segment=1,cohort='all',seed=170,g4seed=110,tpc='',si='',map='',tasks=[])
 (P(t)/'settings.json').write_text(json.dumps(cfg))
 import sample,study,contextlib,io
 for k in masks:
  q=dict(bc=0,slot=0,batch=0,jet_pt=8,eta=.2,phi=3.13,pc_plus=math.remainder(3.13+math.pi/2,2*math.pi),pc_minus=3.13-math.pi/2,raw_entry=9,scaled_gl1=1<<12,event=1009,segment=1,bco=5,truth_bin=1,x=0,y=0,z=1)
  sample.cfg['tasks']=plan.tasks(k)
  with contextlib.redirect_stdout(io.StringIO()):sample.prepare(P(t)/k,[q],0)
  r=json.loads((P(t)/k/'plan.json').read_text())
  assert len(r)==len(plan.tasks(k)) and all(0<x['lxy']<4.5 and x['dr']<.4 for x in r)
  assert len(study.head('prep',1)) and len(study.head('B',32)) and len(study.macro('prep')) and len(study.macro('B'))
 print('Validated',len(masks),'masks and',len(D),'runs')
