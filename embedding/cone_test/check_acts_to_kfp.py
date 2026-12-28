#!/usr/bin/env python3
"""Identify missing KFParticle pairs after silicon matching. DCA values are diagnostic proxies."""
from pathlib import Path
import sys
import os,math,collections,csv,json
from pathlib import Path as P
import ROOT as R
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
directory=Path(__file__).resolve().parent.parent/'out'
root=directory/'jet_cones_i8lzap6e'
acts=directory/'acts_sv_4c75x_ec'

def table(q):
 with q.open()as f:return list(csv.DictReader(f))
base=table(acts/'readback_z3eg9gza/all_probes.csv')
rec={}
hosts={int(r["event"]):r for r in table(root/'common/hosts_79516_00000.csv')}
for item in [root/'KS_JC/first/KFParticle_selections.C']:
 for i,z in enumerate(item.read_text().splitlines(),1):
  if any(y in z for y in ['apply_ks0_topology','apply_lambda_topology','setMinimumTrackPV_DCA_XY','lf_cuts_setMinimumTrackPV_DCA_XY','lf_cuts_setMinTPChits{']) and i<=740:print(i,z)

for task in json.loads((root/'tasks.json').read_text()):
 channel='pipi' if task.startswith('KS') else 'ppi'
 pid={'KS':310,'L':3122,'AL':-3122}[task.split('_')[0]]
 orig=root/task/('first' if task=='KS_JC' else 'rest')
 pvs={}
 for channel1 in ['pipi','ppi']:
  f=R.TFile.Open(str(next((orig/(channel1+'_reco')).glob('output*.root'))))
  for v in f.Get('DecayTree'):
   pvs.setdefault(int(v.eventNumber),set()).add((float(v.primary_vertex_x),float(v.primary_vertex_y)))
  f.Close()
 g=R.TFile.Open(str(next((orig/(channel+'_reco')).glob('output*.root'))))
 tr=g.Get('DecayTree')
 cand=collections.defaultdict(list)
 for e in tr:
  def get(j,n):return int(tr.GetBranch('track_'+str(j)+'_'+n).GetListOfLeaves().At(0).GetValue())
  ids=sorted(get(j,'track_ID') for j in (1,2))
  pdgs=sorted(get(j,'PDG_ID') for j in (1,2))
  cand[int(e.eventNumber)].append((ids,pdgs))
 g.Close()
 rows=table(acts/task/'acts/acts.csv')
 track={(int(t['event']),int(t['id'])):t for t in table(orig/'tracks.csv')}
 truth=[list(map(float,x.split()))for x in (root/task/'truth.txt').read_text().splitlines()]
 for z in base:
  if z["task"]!=task:continue
  ev=int(z['event']);t=truth[int(z['slot'])]
  legs=[];etas=[]
  for i in [15,19]:
   code,x,y,u=t[i:i+4];pt=math.hypot(x,y);et=math.asinh(u/pt);p=math.atan2(y,x)
   etas.append(abs(et))
   legs.append([int(m['id'])for m in rows if int(m['event'])==ev and int(m['charge'])*code>0 and m['status']=='0' and abs(float(m['eta'])-et)<.03 and abs(math.remainder(float(m['phi'])-p,2*math.pi))<.03 and abs(float(m['pt'])/pt-1)<.15])
  pairs=[sorted([i,j])for i in legs[0]for j in legs[1] if i!=j]
  assert len(pairs)==int(z['nacts'])<=1
  entry={k:z[k] for k in ['task','event','slot','truth_pt','lxy','acts','acts_si','kfp','final']}
  entry.update(A=int(max(etas)<1.1),nlegs=sum(bool(i) for i in legs),sameID=0,correct=0)
  if pairs:
   ids=pairs[0];cl=[[int(track[ev,i][m])for m in ['mvtx','intt','tpc']]for i in ids]
   assert int(all(x[0] and x[1] for x in cl))==int(z['acts_si'])
   hypothesis=sorted((int(t[15]),int(t[19])))
   sql=[q for idx,q in cand[ev]if ids==idx]
   entry.update(ids=ids,clusters=cl,sameID=int(bool(sql)),correct=int(hypothesis in sql),tpc_min=min(n[2]for n in cl),mvtx_min=min(n[0] for n in cl),intt_min=min(n[1] for n in cl))
  if int(z['acts_si']):
   def dca(a,v):
    x,y=float(a["x0"])-v[0],float(a["y0"])-v[1]
    pt=float(a["pt0"]);phi=float(a["phi0"]);b=.00299792458*1.38478410243988*int(a["charge"])
    return abs(math.hypot(x+pt*math.sin(phi)/b,y-pt*math.cos(phi)/b)-pt/abs(b))
   legs0=[m for m in rows if int(m['event'])==ev and int(m['id']) in ids]
   assert len(legs0)==2
   vs=(float(hosts[ev]["x"]),float(hosts[ev]["y"]))
   entry['min_reco_dca_vs_host']=min(dca(r,vs)for r in legs0)
   entry['min_reco_dca_vs_pv']=min((dca(r,pv)for r in legs0 for pv in pvs.get(ev,[])),default=None)
   entry['raw_dxy_pv']=min(math.hypot(float(r['x0'])-vs[0],float(r['y0'])-vs[1])for r in legs0)
   print(task,ev,z['final'],entry['tpc_min'],round(entry['min_reco_dca_vs_host'],5),len(pvs.get(ev,[])),round(entry['min_reco_dca_vs_pv'] or -1,5))
  rec[task,ev]=entry
print('pilot',len(rec))
for name,pred in [('A',lambda e:e['A']),('M',lambda e:e['acts']=='1'),('S',lambda e:e['acts_si']=='1'),('K',lambda e:e['final']=='1')]:
 sub=[v for v in rec.values()if pred(v)]
 print(name,len(sub),'M','sum',sum(int(x['acts']) for x in sub),'same,correct,kfp,final',collections.Counter((r['sameID'],r['correct'],r['kfp'],r['final'])for r in sub))
print('NO K', [(q['task'],q['event'],q['ids'],q['tpc_min'],q['sameID'],q['correct'])for q in rec.values() if q['acts_si']=='1' and q['final']=='0'])
print('where S lost',collections.Counter((q['mvtx_min']>0,q['intt_min']>0,float(q['lxy'])>4.5) for q in rec.values()if q['acts']=='1' and q['acts_si']=='0'))
print('by nlegs',collections.Counter((q['A'],q['nlegs'])for q in rec.values()))

if len(sys.argv)==2:
 with Path(sys.argv[1]).open('x') as handle:
  rows=[z for z in rec.values() if int(z["acts_si"])]
  writer=csv.DictWriter(handle,list(rows[0]))
  writer.writeheader()
  writer.writerows(rows)
