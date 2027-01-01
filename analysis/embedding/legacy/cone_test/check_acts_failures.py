#!/usr/bin/env python3
"""Audit ACTS failures relative to truth charge, pT and eta without requiring phi."""
from pathlib import Path
import collections,statistics,json,math,sys,csv
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
out=Path(sys.argv[1]);root=Path((out/'original.txt').read_text())
tasks=json.loads((out/'tasks.json').read_text())
side={k:[list(map(float,s.split()))for s in (root/k/'truth.txt').read_text().splitlines()] for k in tasks}
known={(r['task'],r['event'],r[j+'_id']) for r in read(root/'audit_1naw1e3u/same_ids.csv') for j in ['pos','neg']}
for part in [tasks,['DATA']]:
    tag="embedded" if len(part)>1 else "data"
    alldata=[u for k in part for u in read(out/k/'acts/acts.csv')]
    ok=[z for z in alldata if z["status"]=="0"]
    fail=[z for z in alldata if z["status"]!="0"]
    count=0;lose=set();pt=[];failref=[];keys0=set()
    for x in alldata:
        a=side[x['task']][int(x['slot'])]
        q=int(x["charge"]);s=15 if a[15]*q>0 else 19
        p=math.hypot(a[s+1],a[s+2])
        eta=math.asinh(a[s+3]/p)
        if abs(float(x["pt0"])/p-1)<.15 and abs(float(x['eta0'])-eta)<.03:
            count+=1
            if x['status']!='0':lose.add((x['task'],x['event'],x['id'],x['pt0']))
        if x['status']!='0':
            pt.append(float(x['pt0']))
            if (x['task'],x['event'],x['id']) in known:failref.append(x)
        elif tag=='embedded' and (x['task'],x['event'],x['id']) in known:
            keys0.add((x['task'],x['event'],x['id']))
    print(tag,len(alldata),len(ok),len(fail),'max_failed_pt',max(pt,default=0),'potential/fail',count,len(lose),'failed ref',len(failref) if tag=='embedded' else None,'same_ids_ok',len(keys0))
    print('examples',list(lose)[:6])
    print('fail by pt',dict(collections.Counter('below0.2'if p<.2 else '0.2-0.5' if p<.5 else 'above0.5'for p in pt)))
    print('successful negative paths',sum(float(x['path_cm'])<0 for x in ok), 'over 1m',sum(abs(float(x['path_cm']))>100 for x in ok))
