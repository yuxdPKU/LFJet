#!/usr/bin/env python3
"""Select the track20 host manifest by systematic PPS. Does not submit any job."""
from pathlib import Path as P
from collections import Counter,defaultdict
import hashlib,os,random,math,csv,json,time
import ROOT as R
R.gROOT.SetBatch(True)
os.umask(0o077)
base=P(__file__).resolve().parent
em=base.parents[1]
src=em/'out/track20_count_WK9Uu6'
here=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01')
here.mkdir(exist_ok=True)
out=here/'selection'
out.mkdir(exist_ok=True)
rng_seed=795290028
pilot={18154,23269,8802,26299,11791,16967}
mask=sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
with (base/'allocation.csv').open() as f:
    quota=[{k:int(v)for k,v in r.items()if k!='conditional_expected_gt10'}for r in csv.DictReader(f)]
assert len(quota)==43 and sum(h['first_checkpoint']for h in quota)==16000
# Largest remainder rounding of stage 1 baryon-only quota, per run.
b=[r['first_checkpoint']//8 for r in quota]
for i in sorted(range(len(b)),key=lambda i:quota[i]['first_checkpoint']%8,reverse=True)[:2000-sum(b)]:
    b[i]+=1
def schedule(v,k):
    j=v['first_checkpoint']-k
    return [(1,'all',j),(1,'baryon',k),(2,'all',v['all_species']-j),(2,'baryon',v['lambda_pair']-k),(2,'ks',v['ks_only']),(3,'all',v['validation_hosts'])]
def save(f,rows):
    tmp=f.with_suffix('.tmp')
    with tmp.open('w') as h:
        wr=csv.DictWriter(h,list(rows[0]));wr.writeheader();wr.writerows(rows)
    tmp.replace(f)
def sample(v,k):
    run=v['run']
    rng=random.Random(rng_seed+run)
    f=R.TFile.Open(str(src/f'hosts_{run}.root'))
    t=f.Get('hosts')
    assert t.GetEntries()==v['available']
    t.SetEstimate(t.GetEntries()+1)
    n=t.Draw('event_id','','goff')
    assert n==v['available']
    ids=t.GetV1()
    groups=defaultdict(list)
    for i in range(n):
        seg=int(ids[i])//1000
        if run!=79529 or seg not in pilot:
            groups[seg].append(i)
    available=sum(map(len,groups.values()))
    assert n-available==(268 if run==79529 else 0)
    # All small blocks are eligible. Pool only for PPS; split back into physical units.
    psus=[g for g in groups.values()if len(g)>=32]
    sparse=[g for g in groups.values()if len(g)<32]
    rng.shuffle(sparse)
    rest=[]
    for g in sparse:
        rest.extend(g)
        if len(rest)>=32:
            psus.append(rest)
            rest=[]
    if rest:
        psus[-1]=psus[-1]+rest
    rng.shuffle(psus)
    specs=schedule(v,k)
    assert all(q>=0 for a,c,q in specs) and sum(q for a,c,q in specs)==v['main_hosts']+v['validation_hosts']
    slots=[(a,c,q,min(32,q-j))for a,c,q in specs for j in range(0,q,32)]
    rng.shuffle(slots)
    m=len(slots)
    assert m*max(map(len,psus))<=available,(run,m,available)
    # Exact integer systematic random phase on [0,N). Each selected PSU
    # draws up to 32 event rows by SRS, independently of jet kinematics.
    cursor=rng.randrange(available)
    acc=0;found=0;records=[]
    for ip,g in enumerate(psus):
        acc+=len(g)*m
        if cursor>=acc:continue
        a,c,q,count=slots[found]
        picked=rng.sample(g,count)
        for idx in picked:
            assert t.GetEntry(idx)>0
            ev=int(t.event_id);sg=ev//1000
            assert int(t.run_id)==run and int(t.trigger_mask)&mask and t.jet_pt>5 and abs(t.jet_eta)<=.7 and abs(t.reco_zvtx)<10
            assert (run!=79529 or sg not in pilot) and bool(t.gt10)==(t.jet_pt>10)
            records.append(dict(run=run,event=ev,segment=sg,jet_pt=float(t.jet_pt),eta=float(t.jet_eta),phi=float(t.jet_phi),
              pc_plus=float(t.pc_plus_phi),pc_minus=float(t.pc_minus_phi),jet_z=float(t.reco_zvtx),gt10=int(t.gt10),
              trigger_mask=int(t.trigger_mask),source_entry=int(t.source_entry),stage=a,cohort=c,
              psu=f'p{run}_{ip}',psu_n=len(g),psu_prob=len(g)*m/available,sample_size=count,run_pool=available,
              pi=q/available,weight=available/q,host_row=idx,jet_index=int(t.jet_index)))
        cursor+=available
        found+=1
    f.Close()
    assert found==m and len(records)==len(set(r['event']for r in records))==sum(q for a,c,q in specs)
    assert len(set(r['segment']for r in records))==len(set((r['segment'],r['psu']) for r in records))
    records.sort(key=lambda r:(r['stage'],r['segment'],r['event']))
    return records
if __name__=='__main__':
    t0=time.time()
    merged=[]
    for i,h in enumerate(quota):
        rows=sample(h,b[i])
        save(out/f"sample_{h['run']}.csv",rows)
        merged.extend(rows)
        print(h['run'],len(rows),len(set(r['segment']for r in rows)),round(time.time()-t0,1),flush=True)
    merged.sort(key=lambda r:(r['stage'],r['run'],r['segment'],r['event']))
    unit={}
    for r in merged:
        key=r['run'],r['segment']
        r['unit']=unit.setdefault(key,'u%05d'%(1+len(unit)))
    assert len(merged)==125500 and len(unit)<4700
    assert Counter((x['stage'],x['cohort'])for x in merged)=={(1,'all'):14000,(1,'baryon'):2000,(2,'all'):14000,(2,'baryon'):85100,(2,'ks'):800,(3,'all'):9600}
    save(out/'draw.csv',merged)
    print('draw complete',len(unit),len(merged),flush=True)

