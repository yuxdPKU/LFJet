#!/usr/bin/env python3
"""Join the two independent audit passes and write a compact table for each probe."""
from pathlib import Path
import csv,sys,json,math,os
os.umask(0o077)
first,second=map(lambda p:Path(p).resolve(),sys.argv[1:])
assert first.parent==second.parent
root=first.parent
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def bykey(rows):
    d={(r["task"],r['event']):r for r in rows}
    assert len(d)==len(rows)
    return d
def write(name,rows):
    path=second/name
    with path.open('x') as h:
        wr=csv.DictWriter(h,list(rows[0]),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)
a=bykey(read(first/'events.csv'));assert a==bykey(read(second/'events.csv'))
b=bykey(read(second/'transport.csv'));c=bykey(read(first/'same_ids.csv'));d=bykey(read(second/'transport_pairs.csv'))
assert set(a)==set(b) and set(c)==set(d) and set(c)<=set(a)
assert len(a)==162 and len(c)==37
rows=[]
for key,x in a.items():
    s,y=key
    pid,cone=s.split('_')
    row=dict(species={'KS':'Kshort','L':'Lambda','AL':'Lambdabar'}[pid],region={'JC':'JC','PCp':'PC+','PCm':'PC-'}[cone],
        run=79516,segment=0,event=y,bit12=x["bit12"],jet_pt_GeV_c=x['jet_pt'],truth_pt_GeV_c=x['true_pt'],truth_eta=x['true_eta'],
        Lxy_cm=x['lxy'],decay_radius_cm=x['radius'],added_MVTX=x['mvtx'],added_INTT=x['intt'],added_TPC=x['tpc'],
        raw_matching=x['pair'],helix_diagnostic=b[key]['dca_pair'],helix_with_silicon=b[key]['dca_pair_si'],
        kfp_match=x['kfp'],kfp_fiducial=x['offline'],kfp_with_silicon=x['si_kfp'],final_same_cone=x['same_cone'],
        final_with_raw_pair=x['linked'],control_helix_pair=b[key]['data_dca_pair'],control_kfp_match=x['control_kfp'])
    assert (key in c)==bool(int(x['kfp']))
    for var in ['neg_id','pos_id','mass','reco_pt','reco_dr']:
        row[var]=c[key][var] if key in c else ''
    for var in ['same_ids_raw','same_ids_dca','raw_max_abs_dphi','dca_max_abs_dphi']:
        row[var]=d[key][var] if key in d else ''
    rows.append(row)
summary=[]
for s in ["Kshort","Lambda","Lambdabar"]:
    for r in ["JC","PC+","PC-"]:
        t=[z for z in rows if z['species']==s and z['region']==r]
        assert len(t)==len(set(x['event'] for x in t))==18
        summary.append(dict(species=s,region=r,injected=len(t),**{k:sum(int(z[k])for z in t) for k in list(t[0])[13:23]}))
write("probes.csv",rows);write("groups.csv",summary)
print(*summary,sep="\n")
