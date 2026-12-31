"""Use all eligible Jet tree entries. No V0 requirement. Verify the original BC0 SVTX vertex."""
from pathlib import Path as P
import os,sys,csv,json,random,collections,math,tempfile,shutil
import ROOT as R
R.gROOT.SetBatch(True)
top=P(__file__).resolve().parent
out=P(os.environ['LFSTORE'])
run=sys.argv[1];cfg=json.loads((top/'design.json').read_text())[run];q=cfg['strata']
merge=P('/sphenix/u/xyu3/hftg01/LFJet/run3pp/merge/run3pp_ana591_track50_20261227')
dest=out/'hosts'/run
dest.mkdir(exist_ok=True)
if (dest/'H.ok').exists():sys.exit(0)
R.gInterpreter.AddIncludePath(str(top/'include'))
assert R.gInterpreter.Declare((top/'select.cc').read_text())
def rows(p):return list(csv.DictReader(p.open()))
def publish(data,name):
 f=dest/(name+'.tmp')
 with f.open('w')as h:
  w=csv.DictWriter(h,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 assert len(rows(f))==len(data)
 f.replace(dest/name)
with tempfile.TemporaryDirectory(dir=os.environ['_CONDOR_SCRATCH_DIR'])as d:
 folder=P(d)
 (folder/'exclude').write_text(''.join(str(x)+'\n' for x in cfg['excluded']))
 if not (dest/'draw.csv').exists():
  R.pilotjet.draw(int(run),str(merge/f'all_jet_reco_{run}.root'),d,[h['n']for h in q],[h['draw']for h in q])
  pool=rows(folder/'pool.csv');assert [int(x['N']) for x in pool]==cfg['original'] and len(pool)==5 and all(int(e['entries'])==cfg['entries']for e in pool)
  publish(pool,'pool.csv');publish(rows(folder/'draw.csv'),'draw.csv')
 sel=rows(dest/'draw.csv');assert len(sel)==sum(h['n']for h in q)==len(set(x['event']for x in sel))
 kfile=folder/'keys';kfile.write_text(''.join(x['event']+'\n'for x in sel))
 R.read_track20_pv(str(merge/f'all_vertex_qa_{run}.root'),str(kfile),int(run),str(folder/'pv.csv'))
 pv={r['event']:r for r in rows(folder/'pv.csv')};assert len(pv)==len(sel)
 for j in range(4):
  a=[r for r in sel if int(r['jetbin'])==j];assert len(a)==q[j]['n']
  assert len(q[j]['codes'])==len(a)
  for h,code in zip(a,q[j]['codes']):
   b=int(code[0]); mask=code[1:]
   h.update(pv[h['event']])
   assert abs(float(h['jet_z'])-float(h['z']))<1e-4 and int(h['bc'])==0
   assert [5,7,10,15][j]<float(h['jet_pt'])<=[7,10,15,20][j]
   h.update(truth_bin=b,pi=len(a)/float(h['run_pool']),weight=int(h['run_pool'])/len(a),cohort=mask,stage='Full2',psu=run+'_'+str(j))
 publish(sel,'selected.csv');from plan import make_run;make_run(run);(dest/'H.ok').touch()
 print('H_VERIFIED',run,len(sel))
