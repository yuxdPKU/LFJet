#!/usr/bin/env python3
"""Read-only estimation, adaptive planning and independent conditional closure for track20.
The only writes are new CSV and JSON files below --out. No scheduler operations.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import statistics
from array import array
from collections import Counter, defaultdict
from pathlib import Path

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
try:
    import numpy as np
except ImportError:
    np = None

BINS = (.5, .8, 1.1, 1.4, 1.8, 2.2, 3., 4., 5.)
CONES = ("JC", "PCp", "PCm")
COHORTS = {"all": ("KS", "L", "AL"), "baryon": ("L", "AL"), "ks": ("KS",)}
TYPES = ("KS", "L", "AL", "combined")
TARGET = ("KS", "combined")
PRIOR = {"KS": [2500,2100,3800,2000,1700,3700,7800,5200],
         "combined": [8900,3000,3000,3100,7800,24300,16000,49000]}
LABELS = [(s, i, c) for s in TYPES for i in range(8) for c in CONES]
# Host-level values. The charge mean is a single observation, with the two
# charges and their covariance retained in x and x2.
W, M, S, K, X, M0, S0, K0, KFP, LINK, AMB, PS, WW, WWX, WWXX, XL, XA = range(17)
NAMES = ["M","S","K","M0","S0","K0","KFP","common","amb"]
def check(v, msg):
    if not v:
        raise ValueError(str(msg))

def loadcsv(p):
    with p.open(newline="") as f:
        yield from csv.DictReader(f)

def write(out, name, rows):
    rows=list(rows)
    check(rows, name+" empty")
    p=out/name
    with (out/(name+".partial")).open("w", newline="") as f:
        w=csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    os.replace(out/(name+".partial"), p)

def save_json(out, name, data):
    p=out/(name+".partial")
    p.write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")
    os.replace(p,out/name)

def manifests(root, phase, strict=True):
    units=defaultdict(dict)
    pool={}
    psu_id={}
    signatures={}
    segments={}
    seen=set()
    runs=Counter()
    profiles=Counter()
    counts=Counter()
    for r in loadcsv(root/"manifest.csv"):
        run,ev,seg=int(r["run"]),int(r["event"]),int(r["segment"])
        a=int(r["stage"])
        s=r["cohort"]
        unit=r["unit"]
        ib=int(r["truth_bin"]) if r.get("truth_bin") else -1
        jt=float(r["jet_pt"])
        check(a in (1,2,3) and s in COHORTS and (a<3 or s=="all"),(unit,a,s))
        check(jt>5 and math.isfinite(jt) and (run,ev) not in seen, (run,ev,jt))
        check(a>phase or 0<=ib<8, ("missing bin",unit,ib))
        if a>phase:ib=-1
        seen.add((run,ev))
        psu=(run, r.get("psu") or str(seg))
        # Never split a segment or a PSU between stages, including validation.
        check(segments.setdefault((run,seg),(a,psu))==(a,psu), ("segment leakage",run,seg))
        check(psu_id.setdefault(psu,a)==a, ("PSU leakage",psu))
        check(signatures.setdefault(unit,(a,run,seg,s,psu))==(a,run,seg,s,psu), ("mixed unit",unit))
        check(unit not in ("",".","..") and Path(unit).name==unit, unit)
        pop=float(r["run_pool"]) if r.get("run_pool") else None
        check(pool.setdefault(run,pop)==pop and (pop is None or pop>0), ("run population",run))
        wt=float(r.get("weight") or 1.)
        check(math.isfinite(wt) and wt>0, ("sampling weight",run,ev))
        units[unit][ev]=(ib,wt,jt)
        runs[a,s,run]+=1
        profiles[a,s,ib]+=1
        counts[a,s]+=1
    check(len(set(v is None for v in pool.values()))==1, "mixed run_pool coverage")
    if strict:
        check(len(pool)==43 and len(seen)==125500, ("coverage",len(pool),len(seen)))
        check([sum(counts[a,s] for s in COHORTS) for a in range(1,4)]==[16000,99900,9600],counts)
        check([counts[1,s]+counts[2,s] for s in COHORTS]==[28000,87100,800],counts)
    return units,signatures,pool,runs,profiles,counts

def read_unit(p, sig, hosts):
    stage,run,seg,cohort,psu=sig
    expected={s+"_"+c for s in COHORTS[cohort] for c in CONES}
    grouped={}
    for r in loadcsv(p):
        ev,task,ctrl=int(r["event"]),r["task"],int(r["control"])
        if r.get("run"):
            check(int(r["run"])==run,("run mismatch",run,r["run"]))
        check(ctrl in (0,1) and ev in hosts and task in expected and int(r["segment"])==seg,(p,ev,task))
        key=ev,task,ctrl
        check(key not in grouped, ("duplicate response",p,key))
        ib=hosts[ev][0]
        pt,prob,lxy=map(float,(r["pt"],r["Pshort"],r["Lxy"]))
        check(int(r["ptbin"])==ib and BINS[ib]<=pt<BINS[ib+1] and 0<=lxy<=4.50000001,(p,key,ib,pt,lxy))
        if r.get("jetpt"):check(abs(float(r["jetpt"])-hosts[ev][2])<1e-4,(p,key,"jet pT"))
        scale=.497611/2.6844 if task.startswith("KS_") else 1.115683/7.89
        check(abs(prob+math.expm1(-4.5*scale/pt))<1e-7,("Pshort",p,key))
        m,s,k,f,u,v=(int(r[n]) for n in ("M","S","K","KFP","common","amb"))
        check(int(r["T"])==1 and 0<=k<=s<=m<=1 and 0<=u<=min(k,f) and f<=1 and 0<=v<=m,(p,key))
        grouped[key]=(m,s,k,f,u,v,pt,prob,lxy)
    check(len(grouped)==len(hosts)*len(expected)*2, ("incomplete",p,len(grouped),len(hosts)))
    return grouped

def collect(root,manifest,stages):
    units,sigs,pool,runs,profiles,counts=manifest
    # Selection is uniform inside stage x cohort for the truth-bin shuffle.
    # Estimate stratum exposure for this bin across all eligible groups.
    def invprob(run,sp,ib,wt):
        if pool[run] is None:return wt
        n=sum(runs[a,s,run]*profiles[a,s,ib]/counts[a,s] for a in stages for s,v in COHORTS.items()
              if sp in v and counts[a,s])
        check(n>0,(run,sp,ib))
        return pool[run]/n

    blocks=defaultdict(dict)
    raw=defaultdict(Counter)
    run_summary=defaultdict(Counter)
    psus=defaultdict(set)
    weight={}
    for unit in sorted(units):
        a,run,seg,cohort,psu=sigs[unit]
        if a not in stages:continue
        g=read_unit(root/"units"/unit/"responses.csv",sigs[unit],units[unit])
        # Resample actual PSUs, preserving all events, orientations and species.
        psus[a,run,cohort].add(psu)
        rc=run_summary[a,run]
        rc["units"]+=1
        for ev,(ib,wt,jt) in units[unit].items():
            rc["hosts"]+=1
            rc["gt10"]+=int(jt>10)
            rc[cohort]+=1
            for cone in CONES:
                pairs={}
                for sp in COHORTS[cohort]:
                    r=g[ev,sp+"_"+cone,0];d=g[ev,sp+"_"+cone,1]
                    check(r[6:]==d[6:],("different injected and control truth",unit,ev,sp))
                    v=r[:3]+d[:3]+r[3:6]
                    x=r[2]*r[7]
                    pairs[sp]=(v,x,r[7],x,x)
                    rc["T"]+=1
                    for t,y in zip(NAMES,v):rc[t]+=y
                if cohort!="ks":
                    l,lx,lp,_,_=pairs["L"];al,ax,ap,_,_=pairs["AL"]
                    pairs["combined"]=(tuple(u+v for u,v in zip(l,al)),(lx+ax)/2,(lp+ap)/2,lx,ax)
                for sp,(v,x,prob,lx,ax) in pairs.items():
                    key=(sp,ib,cone)
                    c=raw[key]
                    c["hosts"]+=1
                    size=2 if sp=="combined" else 1
                    c["T"]+=size
                    for t,y in zip(NAMES,v):c[t]+=y
                    sid="L" if sp=="combined" else sp
                    k=run,sid,ib
                    if pool[run] is None:w=wt
                    else:
                        if k not in weight:weight[k]=invprob(run,sid,ib,wt)
                        w=weight[k]
                    if psu not in blocks[key]:blocks[key][psu]=array("d",[0.]*17)
                    vec=blocks[key][psu]
                    m,s,u,m0,s0,u0,f,link,amb=(w*y/size for y in v)
                    vals=(w,m,s,u,w*x,m0,s0,u0,f,link,amb,w*prob,w*w,w*w*x,w*w*x*x,w*lx,w*ax)
                    for t,y in enumerate(vals):vec[t]+=y
    return blocks,raw,run_summary,psus

def strata(psus):
    out=[]
    singles=[]
    seen=set()
    for key in sorted(psus):
        v=sorted(psus[key])
        check(not seen.intersection(v), ("PSU shared between design strata",key))
        seen.update(v)
        if len(v)==1:singles+=v
        else:out.append(v)
    if len(singles)>1:out.append(singles)
    elif singles:
        check(bool(out),"insufficient PSUs for variance")
        min(out,key=len).extend(singles)
    return out,len(singles)

def stochastic(groups,nboot,seed):
    # Same multiplicities are applied to all cells. Each PSU includes all
    # orientations, probe copies, charges and data-only controls.
    rng=random.Random(seed)
    idx=[b for g in groups for b in g]
    weights={b:array('H',[0])*nboot for b in idx}
    for g in groups:
        for i in range(nboot):
            for b in rng.choices(g,k=len(g)):weights[b][i]+=1
    if np is not None:
        mat=np.asarray([weights[b] for b in idx],dtype='float64')
        return {b:i for i,b in enumerate(idx)},mat
    return weights,None

def boot_values(v,stoch,nboot):
    bm,mat=stoch
    if mat is not None:
        series=np.asarray([[r[W],r[X]]for r in v.values()],dtype='float64').T
        num=series@mat[[bm[b]for b in v]]
        return [a/b if b>0 else None for b,a in zip(num[0].tolist(),num[1].tolist())]
    total=[0.]*nboot;passed=[0.]*nboot
    for b,r in v.items():
        den,x=r[W],r[X]
        for i,t in enumerate(bm[b]):
            if t:total[i]+=den*t;passed[i]+=x*t
    return [a/b if b>0 else None for a,b in zip(passed,total)]

def totals(v):
    return [sum(x)for x in zip(*v.values())]

def linear(v,groups,tt,n,d):
    if tt[d]<=0:return None,None
    f=tt[n]/tt[d]
    if f<=0 or len(v)<2 or f==1:return f,None
    q=0.
    for g in groups:
        residual=[v[b][n]-f*v[b][d] for b in g if b in v]
        q+=max(0.,sum(a*a for a in residual)-sum(residual)**2/len(g))*len(g)/(len(g)-1)
    return f,math.sqrt(q)/tt[d] if q else None

def quant(v,p):
    if not v:return None
    return v[min(len(v)-1,math.floor(p*len(v)))]

def result(blocks,raw,psus,nboot,seed):
    groups,nsingle=strata(psus)
    stoch=stochastic(groups,nboot,seed)
    stats={};boots={}
    for key in LABELS:
        sp,i,cone=key
        b=blocks[key]; cnt=raw[key]
        check(len(b)>0, ("No host exposure",key))
        tt=totals(b)
        row=dict(species=sp,truth_bin=i,lo=BINS[i],hi=BINS[i+1],cone=cone,
                 hosts=cnt["hosts"],runs=len(set(run for run,z in b)),PSUs=len(b),
                 passed_PSUs=sum(x[X]>0 for x in b.values()),T=cnt["T"],**{k:cnt[k]for k in NAMES})
        row["weight_ess"]=tt[W]**2/tt[WW]
        for name,num,den in (("tracking",M,W),("silicon",S,M),("selection",K,S),
                             ("selection_inc_si",K,M),("short",K,W),("proxy",X,W),
                             ("ctrl_pair",M0,W),("ctrl_final",K0,W),("pshort",PS,W),
                             ("kfp_check",KFP,W),("ambiguous",AMB,W)):
            row[name],row[name+"_se"]=linear(b,groups,tt,num,den)
        vals=boot_values(b,stoch,nboot)
        v=sorted(x for x in vals if x is not None)
        mu=row["proxy"]
        se=statistics.stdev(v) if len(v)>1 and 0<mu<1 else None
        if se==0:se=None
        row["boot_se"]=se
        row["boot16"]=quant(v,.16) if se else None
        row["boot84"]=quant(v,.84) if se else None
        row["boot_no_den"]=nboot-len(v)
        row["boot_zero"]=sum(x==0 for x in v)
        row["relative_se"]=max(se,row["proxy_se"])/mu if se and row["proxy_se"] and mu else None
        row["target"]=sp in TARGET
        row["status"]=("unresolved" if row['relative_se'] is None or row['passed_PSUs']<2
                       else ("pass" if row["relative_se"]<=.05 else "miss"))
        row['independent_rel_se']=None
        if mu>0 and cnt['hosts']>1:
            x=max(0.,tt[WWXX]-2*mu*tt[WWX]+mu*mu*tt[WW])
            row['independent_rel_se']=math.sqrt(x*cnt['hosts']/(cnt['hosts']-1))/tt[X]
        stats[key]=row;boots[key]=vals
    return stats,boots,nsingle

def uncertainty(v):
    w=[x for x in v if x is not None]
    return statistics.stdev(w) if len(w)>1 and min(w)<max(w) else None

def contrasts(stats,boots):
    charge=[];cones=[]
    for i in range(8):
        for cone in CONES:
            l=("L",i,cone);a=("AL",i,cone)
            for f in [.4,.5,.6]:
                val=f*stats[l]['proxy']+(1-f)*stats[a]['proxy']
                v=[(f*x+(1-f)*y if x is not None and y is not None else None) for x,y in zip(boots[l],boots[a])]
                delta=[(x-y if x is not None and y is not None else None)for x,y in zip(boots[l],boots[a])]
                if f==.5:check(abs(val-stats["combined",i,cone]["proxy"])<1e-10,("charge mean",i,cone))
                charge.append(dict(truth_bin=i,cone=cone,lambda_fraction=f,estimate=val,se=uncertainty(v),
                                   L_minus_AL=stats[l]['proxy']-stats[a]['proxy'],diff_se=uncertainty(delta)))
        for sp in TYPES:
            keys=[(sp,i,c)for c in CONES]
            def diff(x,y,z):
                if None not in (x,y,z):return x-(y+z)/2
            obs=diff(*(stats[k]['proxy']for k in keys))
            v=[diff(*r) for r in zip(*(boots[k]for k in keys))]
            cones.append(dict(species=sp,truth_bin=i,JC_minus_PCmean=obs,se=uncertainty(v)))
    return charge,cones

def distribute(q,target,order):
    # Largest marginal fractional benefit when filling spare slots.
    import heapq
    heap=[(-target[i]/(q[i]+1),i) for i in order]
    heapq.heapify(heap)
    def take():
        _,i=heapq.heappop(heap)
        q[i]+=1
        heapq.heappush(heap,(-target[i]/(q[i]+1),i))
        return i
    return take

def apportion(used,needs,budgets):
    # Fraction of all requested cell sizes simultaneously achievable with
    # exact cohort budgets. Shared hosts in bin i satisfy both targets.
    A,B,C=[budgets[s] for s in COHORTS]
    bins=range(8)
    def deficits(f):
        return [[max(0,math.ceil(f*b)-a) for a,b in zip(used[s],needs[s])]for s in TARGET]
    def feasible(x,y):
        return (sum(x)<=A+C and sum(y)<=A+B and
                sum(max(u,v)for u,v in zip(x,y))<=A+B+C)
    lo,hi=0.,1.
    while feasible(*deficits(hi)):hi*=2
    for _ in range(65):
        mid=(lo+hi)*.5
        if feasible(*deficits(mid)):lo=mid
        else:hi=mid
    x,y=deficits(lo)
    common=[min(u,v)for u,v in zip(x,y)]
    share=[0]*8
    for i in sorted(bins,key=lambda i:common[i],reverse=True):
        share[i]=min(common[i],A-sum(share))
    for deficit,extra in [(x,C),(y,B)]:
        required=max(0,sum(max(0,deficit[i]-share[i])for i in bins)-extra)
        for i in sorted(bins,key=lambda i:deficit[i]-share[i],reverse=True):
            take=min(max(0,deficit[i]-share[i]),A-sum(share),required)
            required-=take
            share[i]+=take
        check(sum(max(0,deficit[i]-share[i])for i in bins)<=extra,"feasibility")
    while sum(share)<A:
        # Additional shared slots can displace a dedicated slot.
        j=max(bins,key=lambda i:max(needs[s][i]/(used[s][i]+share[i]+1) for s in TARGET))
        share[j]+=1
    out={"all":share}
    for sp,sub,budget,d in [("KS","ks",C,x),("combined","baryon",B,y)]:
        q=[max(0,d[i]-share[i])for i in bins]
        tot=[q[i]+share[i]+used[sp][i]for i in bins]
        take=distribute(tot,needs[sp],bins)
        for _ in range(budget-sum(q)):q[take()]+=1
        out[sub]=q
    for s,v in out.items():check(sum(v)==budgets[s] and min(v)>=0,(s,v,budgets))
    return out,lo

def adaptive(stats,counts):
    used={s:[]for s in TARGET};needs={s:[]for s in TARGET};details={}
    for s in TARGET:
        for i in range(8):
            q=[stats[s,i,c] for c in CONES]
            n=q[0]['hosts']
            check(all(v['hosts']==n for v in q),("unequal cone exposure",s,i))
            req=[]
            unresolved=0
            for r in q:
                if r['status']=='unresolved':unresolved+=1
                if r['relative_se'] is not None:
                    rel=max(r['relative_se'], r['independent_rel_se'] or 0.)
                    req.append(math.ceil(n*(rel/.05)**2))
            # Keep original review target as a fallback for an unresolved
            # cone; capped by the total available slots in apportion().
            target=max([1]+req+([PRIOR[s][i]] if unresolved else []))
            used[s].append(n);needs[s].append(target)
            details[s,i]=dict(species=s,truth_bin=i,lo=BINS[i],hi=BINS[i+1],
                              phase1_hosts=n,phase1_K=sum(r['K']for r in q),
                              unresolved_cones=unresolved,weakest_5pct_hosts=target,
                              original_plan=PRIOR[s][i],min_passed_psus=min(r['passed_PSUs']for r in q))
    budgets={s:counts[2,s] for s in COHORTS}
    out,f=apportion(used,needs,budgets)
    for (s,i),row in details.items():
        add=out['all'][i]+out['ks' if s=='KS'else 'baryon'][i]
        total=row['phase1_hosts']+add
        row.update(phase2_hosts=add,main_hosts=total,
                   projected_re=0.05*math.sqrt(row['weakest_5pct_hosts']/total) if not row['unresolved_cones'] else None,
                   projected_status=('unresolved' if row['unresolved_cones'] else 'pass' if total>=row['weakest_5pct_hosts'] else 'miss'))
    q=[dict(cohort=s,truth_bin=i,hosts=out[s][i])for s in COHORTS for i in range(8)]
    return q,list(details.values()),f

def closure(train,btrain,test,btest):
    rows=[]
    for k in LABELS:
        a,b=train[k],test[k]
        x,y=a['proxy'],b['proxy']
        se1,se2=a['boot_se'],b['boot_se']
        sig=math.hypot(se1,se2) if se1 and se2 else None
        ratio=y/x if x else None
        rs=math.hypot(se2,ratio*se1)/x if sig and x else None
        vals=[v/u if u and v is not None else None for u,v in zip(btrain[k],btest[k])]
        rows.append(dict(species=k[0],truth_bin=k[1],cone=k[2],target=a['target'],
                         train_T=a['T'],train_K=a['K'],test_T=b['T'],test_K=b['K'],
                         train_proxy=x,test_proxy=y,difference=y-x,difference_se=sig,
                         pull=(y-x)/sig if sig else None,ratio=ratio,ratio_se=rs,
                         ratio_boot_se=uncertainty(vals) if rs else None,
                         test_count_equiv_expected=b['T']*x,test_count_equiv_observed=b['T']*y,
                         ratio_invalid_boot=sum(u is None for u in vals),
                         sparse=min(a['passed_PSUs'],b['passed_PSUs'])<10))
    return rows

def run(args,strict=True):
    root=args.root.resolve()
    mf=manifests(root,args.phase,strict)
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    # Prevent a failed rerun from leaving an older success indicator.
    check(not (out/'summary.json').exists(), "Output already complete. Choose a new --out directory.")
    meta=dict(phase=args.phase,manifest_sha256=hashlib.sha256((root/'manifest.csv').read_bytes()).hexdigest(),
              weighting='expected_bin_exposure' if None not in mf[2].values() else 'weight_field_or_one',
              draws=args.draws,seed=args.seed,bootstrap_backend='numpy' if np is not None else 'stdlib')
    def section(label,stages,seed):
        blocks,raw,run_summary,psus=collect(root,mf,stages)
        stats,boots,nsingle=result(blocks,raw,psus,args.draws,seed)
        write(out,label+'_efficiency.csv',stats.values())
        write(out,label+'_runs.csv',[dict(stage=a,run=r,**{k:u[k]for k in ['units','hosts','gt10','all','ks','baryon','T']+NAMES})for (a,r),u in sorted(run_summary.items())])
        charge,cones=contrasts(stats,boots)
        write(out,label+'_charge.csv',charge);write(out,label+'_cones.csv',cones)
        primary=[x for x in stats.values()if x['target']]
        totals=Counter()
        for z in run_summary.values():totals.update(z)
        meta[label]=dict(counts=dict(totals),singleton_strata=nsingle,
            coverage=dict(Counter(x['status']for x in primary)), 
            sparse=[(x['species'],x['truth_bin'],x['cone']) for x in primary if x['passed_PSUs']<10],
            max_relative_se=max((x['relative_se']for x in primary if x['relative_se'] is not None),default=None))
        print(label,totals['hosts'],totals['T'],totals['K'],meta[label]['coverage'],flush=True)
        return stats,boots
    if args.phase==1:
        stats,_=section('stage1',(1,),args.seed)
        q,detail,f=adaptive(stats,mf[-1])
        write(out,'stage2_quota.csv',q)
        write(out,'projection.csv',detail)
        meta['allocation']=dict(max_simultaneous_demand_fraction=f,
            remaining_hosts=sum(x['hosts'] for x in q),
            unresolved=[x for x in detail if x['unresolved_cones']],
            projection=dict(Counter(x['projected_status']for x in detail)))
        print('projection',meta['allocation']['projection'],'fraction',round(f,5))
    else:
        train,bt=section('main',(1,2),args.seed)
        if args.phase==3:
            test,bv=section('holdout',(3,),args.seed+1)
            rows=closure(train,bt,test,bv)
            write(out,'closure.csv',rows)
            primary=[r for r in rows if r['target']]
            meta['closure']=dict(type='Conditional weighted recovery, held-out runs/segments are independent by segment only',
                unavailable=sum(r['pull'] is None for r in primary),sparse=sum(r['sparse']for r in primary),
                above_three=[r for r in primary if r['pull'] is not None and abs(r['pull'])>=3])
            print('closure',len(primary),'unavailable',meta['closure']['unavailable'],'sparse',meta['closure']['sparse'])
    save_json(out,'summary.json',meta)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--phase',type=int,required=True,choices=(1,2,3))
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--draws',type=int,default=1000)
    parser.add_argument('--seed',type=int,default=20261227)
    args=parser.parse_args()
    check(50<=args.draws<=10000,'Use between 50 and 10000 block-bootstrap draws')
    run(args)
