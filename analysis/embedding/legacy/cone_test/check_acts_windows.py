#!/usr/bin/env python3
"""Compare identical extrapolation direction and kinematic cuts on all injected probes."""
import csv,sys,json,math,itertools,collections
from pathlib import Path
out=Path(sys.argv[1]).resolve()
src=Path((out/'original.txt').read_text())
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
tasks=json.loads((out/'tasks.json').read_text())
sides={k:[list(map(float,j.split()))for j in (src/k/'truth.txt').read_text().splitlines()]for k in tasks}
pairs=read(src/'audit_1naw1e3u/same_ids.csv')
labels={(x['task'],x['event']):{int(x['neg_id']),int(x['pos_id'])}for x in pairs}
records=[]
for mode in ['INJECT','CONTROL']:
    grouped=collections.defaultdict(list)
    for k in tasks if mode=='INJECT' else ['DATA']:
        for r in read(out/k/'acts/acts.csv'):grouped[r['task'],r['event']].append(r)
    assert len(grouped)==162
    for tag,tracks in grouped.items():
        k,evt=tag
        v=sides[k][int(tracks[0]['slot'])]
        results={}
        for win in [.02,.03,.04]:
            for model in ['uniform','acts']:
                matched=[]
                for tr in tracks:
                    q=int(tr['charge'])
                    i=15 if q*v[15]>0 else 19
                    tx,ty,tz=v[i+1:i+4]
                    pt=math.hypot(tx,ty)
                    if model=='uniform':
                        a=float(tr['pt0']); f=float(tr['phi0']); e=float(tr['eta0'])
                        c=.00299792458*1.3847841024398804*q
                        f=math.atan2(a*math.sin(f)+c*(float(tr['x0'])-v[9]),a*math.cos(f)-c*(float(tr['y0'])-v[10]))
                    else:
                        if tr['status']!='0':continue
                        a=float(tr['pt']);e=float(tr['eta']);f=float(tr['phi'])
                    if abs(a/pt-1)<.15 and abs(e-math.asinh(tz/pt))<.03 and abs(math.remainder(f-math.atan2(ty,tx),math.tau))<win:
                        matched.append((q,int(tr['id'])))
                ms=[{i,j}for (q,i),(r,j) in itertools.combinations(matched,2)if q*r<0]
                results[win,model]=ms
        records.append((mode,tag,results))
for m in ['INJECT','CONTROL']:
    for width in [.02,.03,.04]:
        rows=[(tag,res[width,'uniform'],res[width,'acts'])for mode,tag,res in records if mode==m]
        print(m,width,'uniform,ACTS',sum(bool(a)for _,a,b in rows),sum(bool(b)for _,a,b in rows),
          'same IDs',sum(labels.get(tag,None)in b for tag,a,b in rows) if m=='INJECT' else '-',
          'different',sum(a!=b for tag,a,b in rows),'multi',sum(len(b)>1 for tag,a,b in rows))
        if width==.03:print('differences',[r for r in rows if r[1]!=r[2]][:6])
