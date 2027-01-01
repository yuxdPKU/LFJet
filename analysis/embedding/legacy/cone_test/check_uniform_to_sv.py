#!/usr/bin/env python3
"""Keep the same direction, measured momentum and endpoints when testing a uniform field."""
import os,sys,json,csv,math,statistics,tempfile,collections
from pathlib import Path
base=Path(sys.argv[1]).resolve()
src=Path((base/"original.txt").read_text())
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
results=next(p for p in sorted(base.glob("readback_*")) if (p/'same_pairs.csv').exists())
same=read(results/'same_legs.csv')
T={}
for k in json.loads((base/'tasks.json').read_text()):
    side=[list(map(float,s.split()))for s in (src/k/'truth.txt').read_text().splitlines()]
    for row in read(base/k/'acts/acts.csv'):
        tag=(k,int(row['event']),int(row['id']))
        T[tag]=(row,side[int(row["slot"])])
wrap=lambda a:math.remainder(a,2*math.pi)
groups=collections.defaultdict(list)
for x in same:
    tag=(x['task'],int(x['event']),int(x['track']))
    r,d=T[tag]
    q=float(r['charge']);k=.00299792458*1.3847841024398804*q
    phi=float(r['phi0']);pt=float(r['pt0'])
    u=math.atan2(pt*math.sin(phi)+k*(float(r['x0'])-d[9]),pt*math.cos(phi)-k*(float(r['y0'])-d[10]))
    x['uniform_reco_at_sv_dphi']=wrap(u-float(x['truth_phi']))
    x['acts_minus_uniform_dphi']=wrap(float(r['phi'])-u)
    x.update(pt0=r['pt0'],phi0=r['phi0'],svx=d[9],svy=d[10],svz=d[11],x0=r['x0'],y0=r['y0'],z0=r['z0'])
    groups[tag[:2]].append(x)
gt=lambda r,k:max(abs(float(x[k]))for x in r)
summary={k:sum(gt(G,k)<.03 for G in groups.values())for k in ['raw_dphi','helix_dphi','uniform_reco_at_sv_dphi','acts_dphi','kfp_dphi']}
print('SUMMARY',summary)
print('Abs ACTS vs uniform field, same direction, all 74 tracks',statistics.median(abs(r['acts_minus_uniform_dphi']) for r in same),max(abs(r['acts_minus_uniform_dphi']) for r in same))
print('different classifications',[t for t,g in groups.items()if (gt(g,'acts_dphi')<.03)!=(gt(g,'uniform_reco_at_sv_dphi')<.03)])
for t in [('AL_PCm',937),('L_PCp',65)]:
 for x in groups[t]:
    print(t,[(k,round(float(x[k]),6))for k in ['track','truth_pt','pt0','raw_dphi','helix_dphi','uniform_reco_at_sv_dphi','acts_dphi','kfp_dphi','acts_minus_uniform_dphi','dxy','dz']])
with (results/'reference_comparison.csv').open('x') as f:
    w=csv.DictWriter(f,list(same[0]));w.writeheader();w.writerows(same)
print('DIR',results)
