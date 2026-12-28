#!/usr/bin/env python3
"""Independent track direction test with a constant axial field. Not an efficiency correction."""
import math,statistics,collections,csv,json,re,itertools
from audit import root,read,out,save,angle,like,tasks,hosts,targets,baseline,observations,records
import ROOT as R
log=(root/"KS_JC/first/reco.log").read_text()
field=re.search(r'Magnetic field map: (.*?root)',log)[1]
g=R.TFile.Open(field)
grid=g.Get("fieldmap")
assert grid.Draw("bz","x==0 && y==0 && z==0","goff")==1
bz=float(grid.GetV1()[0])
g.Close()
print("Bz",bz,"T")
assert 1.3<bz<1.5
def rotate(z,x,y):
    k=.00299792458*bz*z["q"]
    return dict(z,phi=math.atan2(z["pt"]*math.sin(z["phi"])+k*x,z["pt"]*math.cos(z["phi"])-k*y))
def match(legs,t):
    links=[[i for i,u in t.items() if u['bc']==0 and like(u,v)] for v in legs.values()]
    a={tuple(sorted(x))for x in itertools.product(*links) if x[0]!=x[1]}
    return a
counts=[]
matched=[]
for key in tasks:
    obs=observations(key)
    probes=[list(map(float,s.split()))for s in (root/key/'truth.txt').read_text().splitlines()]
    for i,(a,h) in enumerate(zip(probes,hosts)):
        seq=int(h['event']);dau=targets(a);tr=obs['tracks'][seq]
        dca={q:rotate(z,a[9],a[10]) for q,z in dau.items()}
        atpv={q:rotate(z,a[9]-a[3],a[10]-a[4]) for q,z in dau.items()}
        raw=match(dau,tr);approx=match(dca,tr);pv=match(atpv,tr)
        ctl=match(dca,baseline['tracks'][seq])
        r=next(r for r in records if r['task']==key and r['event']==seq)
        assert bool(raw)==bool(r['pair'])
        counts.append(dict(task=key,event=seq,slot=i,lxy=a[13],raw_pair=int(bool(raw)),dca_pair=int(bool(approx)),pv_pair=int(bool(pv)),data_dca_pair=int(bool(ctl)),
           dca_pair_si=int(any(all(tr[j]['mvtx']>0 and tr[j]['intt']>0 for j in ab)for ab in approx)),kfp=r['kfp'],selected=r["same_cone"]))
        for c in obs['reco']['pipi' if a[1]==310 else 'ppi'].get(seq,[]):
            legs=c['legs']
            if c['pid']!=a[1] or any(u['bc']!=0 or not like(u,dau[u['q']])for u in legs):continue
            pair=tuple(sorted(u["id"] for u in legs))
            z=dict(task=key,event=seq,lxy=a[13],same_ids_raw=int(pair in raw),same_ids_dca=int(pair in approx),same_ids_pv=int(pair in pv),selected=r["same_cone"])
            for name,target in [('raw',dau),('dca',dca),('pv',atpv)]:
                z[name+'_max_abs_dphi']=max(abs(angle(tr[u['id']]['phi']-target[u['q']]['phi']))for u in legs)
            matched.append(z)
save('transport.csv',counts)
save('transport_pairs.csv',matched)
for label,pred in [('total',lambda x:True),('long',lambda x:x["lxy"]>4.5),('short',lambda x:x["lxy"]<=4.5),('selected',lambda x:x['selected'])]:
    dat=[x for x in counts if pred(x)]
    pairs=[x for x in matched if pred(x)]
    print('DIAGNOSTIC',label,len(dat),{k:sum(z[k] for z in dat)for k in list(counts[0])[4:]})
    print('SAME PAIR',label,len(pairs),{k:sum(z[k] for z in pairs) for k in list(pairs[0])[3:6]})
    print('MEDIAN',label,[round(statistics.median(z[k] for z in pairs),5)for k in list(pairs[0])[-3:]])
print('Provenance',field)
