#!/usr/bin/env python3
"""Validate run-indexed draw and vertex records; export atomically."""
import csv,os,json,sys,time,math
from collections import Counter,defaultdict
from pathlib import Path as P
os.umask(0o077)
root=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01')
d=root/'selection'
def read(p):
    with p.open()as g:return list(csv.DictReader(g))
def save(f,rows):
    tmp=f.with_suffix('.tmp')
    with tmp.open('w') as h:
        wr=csv.DictWriter(h,list(rows[0]));wr.writeheader();wr.writerows(rows)
    tmp.replace(f)
items=read(d/'draw.csv')
by=defaultdict(list)
for r in items:by[r['run']].append(r)
assert len(items)==len({(x['run'],x['event'])for x in items})==125500
assert len(set(r['unit']for r in items))==len(set((r['run'],r['segment'])for r in items))==4093
assert len(set((r['run'],r['segment'],r['stage'],r['cohort'])for r in items))==4093
assert max(Counter(r['unit']for r in items).values())<=32
assert len(by)==43
needed=set(by)
for attempt in range(650):
    for run in sorted(needed):
        vfile=d/f'pv_{run}.csv'
        if not vfile.exists():continue
        pv={h['event']:h for h in read(vfile)}
        assert len(pv)==len(by[run])
        for r in by[run]:
            r.update(pv[r['event']])
            assert r['bc']=='0' and abs(float(r['z'])-float(r['jet_z']))<1e-4
            assert all(math.isfinite(float(r[k])) for k in ('x','y','z'))
            assert int(r['segment'])==int(r['event'])//1000
        save(d/f'hosts_{run}.csv',by[run])
        print('Ready',run,flush=True)
        needed.remove(run)
    if not needed:break
    if '--partial' in sys.argv:sys.exit(0)
    time.sleep(5)
assert not needed,needed
summary=[]
for stage in ('1','2','3','all'):
    y=[r for r in items if stage=='all'or r['stage']==stage]
    save(root/('hosts'+(''if stage=='all'else stage)+'.csv'),y)
    summary.append(dict(stage=stage,hosts=len(y),units=len(set(r['unit']for r in y)),n_run=len(set(r['run']for r in y)),cohorts=dict(Counter(r['cohort']for r in y)),gt10=sum(int(r['gt10'])for r in y),max_dz=max(abs(float(r['jet_z'])-float(r['z']))for r in y)))
(d/'manifest_summary.json').write_text(json.dumps(summary,indent=1))
print(summary,flush=True)

