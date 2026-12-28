#!/usr/bin/env python3
"""Summarize 2k paired BC0 probes by host, species, cone and truth bin."""
from study import *
import math,statistics,collections,tempfile
from collections import defaultdict,Counter
def write(name,rows):
    assert rows
    with (out/name).open('x') as f:
        wr=csv.DictWriter(f,rows[0]);wr.writeheader();wr.writerows(rows)
def ratio(group,x,y):
    v=defaultdict(lambda:[0.,0.])
    for r in group:
        a=v[r['event']]
        a[0]+=r[x];a[1]+=r[y]
    n=len(v)
    d=sum(d for a,d in v.values())
    if d==0:return ('','')
    f=sum(a for a,d in v.values())/d
    u=sum((a-f*d)**2 for a,d in v.values())
    se=(n/(n-1)*u)**.5/d if n>1 and 0<f<1 and u>0 else None
    return round(f,7),round(se,7) if se is not None else ''
def stats(rows):
    counts={k:sum(r[k]for r in rows) for k in ('T','M','S','K','KFP','common','amb','M0','S0','K0','KFP0')}
    q=dict(hosts=len(set(r['event']for r in rows)),**counts)
    for name,x,y in [('short_fraction','Pshort','T'),('tracking','M','T'),('silicon','S','M'),('selection','K','S'),('selection_inc_si','K','M'),('short_total','K','T'),('full_zero_tail','PK','T'),('ctrl_pair','M0','T'),('ctrl_final','K0','T')]:
        q[name],q[name+'_se']=ratio(rows,x,y)
    return q
def ranges(r):
    yield 'all','all'
    yield 'pt',str(r['ptbin'])
    yield 'eta',str(min(9,max(0,int((r['eta']+1.1)/.22))))
    yield 'Lxy',str(min(8,int(r['Lxy']/.5)))
    yield 'dR',str(min(3,int(r['dr']/.1)))
def summarize():
    raw=[];jobs=[]
    for i in range(40):
        b=root/f'b{i:02d}'
        assert (b/'analyze.ok').exists()
        raw.extend(read(b/'responses.csv'))
        jobs.extend(json.loads((b/'checks.json').read_text()))
    assert len({e[0]for e in jobs})==len(jobs)==8690
    assert len(raw)==36000
    tables=[{},{}]
    for r in raw:
        for k in ('event','slot','segment','batch','gt10','ptbin','T','M','S','K','KFP','common','amb','control'):r[k]=int(r[k])
        for k in ('Pshort','pt','eta','Lxy','dr','jetpt'):r[k]=float(r[k])
        assert 0<=r['K']<=r['S']<=r['M']<=r['T']==1
        assert 0<=r['Lxy']<=4.5 and r['Pshort']>0
        key=(r['event'],r['task'])
        assert key not in tables[r['control']]
        tables[r['control']][key]=r
    probe,ctrl=tables
    assert len(probe)==18000 and probe.keys()==ctrl.keys()
    groups=defaultdict(list)
    for k,r in probe.items():
        c=ctrl[k]
        assert all(r[t]==c[t] for t in ['slot','segment','batch','gt10','ptbin','pt','Lxy','Pshort'])
        for t in ('M','S','K','KFP'):r[t+'0']=c[t]
        r['PK']=r['Pshort']*r['K']
        p,a=r['task'].split('_')
        for jet in ('all','high' if r['gt10'] else 'low'):
            for species in ('all',p):
                for cone in ('all',a):
                    for dim,value in ranges(r):groups[jet,species,cone,dim,value].append(r)
    summary=[dict(jet=j,species=p,cone=c,axis=dim,bin=v,**stats(g)) for (j,p,c,dim,v),g in sorted(groups.items())]
    assert sum(r['T'] for r in summary if r['jet']!='all' and r['species']!='all' and r['cone']!='all' and r['axis']=='pt')==18000
    assert all(r['T']==125 for r in summary if r['jet']!='all' and r['species']!='all' and r['cone']!='all' and r['axis']=='pt')
    write('efficiencies.csv',summary)
    write('probes.csv',list(probe.values()))
    write('controls.csv',list(ctrl.values()))
    write('jobs.csv',[dict(task=t,tracks=n,kfp_rows=k,acts_fail=fail) for t,n,k,fail in jobs])
    brief=[s for s in summary if s['axis']=='all' and (s['jet']=='all' or (s['species']=='all' and s['cone']=='all'))]
    (out/'summary.json').write_text(json.dumps(brief,indent=1))
    for q in brief:
        print(q['jet'],q['species'],q['cone'],*[q[k]for k in ['T','M','S','K','KFP','common','amb','M0','K0','short_total','full_zero_tail']])
if __name__=='__main__':
    out=P(tempfile.mkdtemp(prefix='result_',dir=root))
    print(out)
    summarize()
