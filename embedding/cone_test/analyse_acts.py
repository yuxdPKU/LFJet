#!/usr/bin/env python3
"""Compare tracks at their ACTS perigee about the injected SV to generator daughters."""
import sys,os,json,csv,math,collections,itertools,statistics,tempfile
from pathlib import Path
os.umask(0o077)
here=Path(__file__).resolve().parent
new=Path(sys.argv[1]).resolve()
base=Path((new/'original.txt').read_text().strip())
dest=Path(tempfile.mkdtemp(prefix='readback_',dir=new))
print("Readback",dest)
tasks=json.loads((new/"tasks.json").read_text())
def read(f):
    with f.open() as g: return list(csv.DictReader(g))
def write(name,rows):
    with (dest/name).open('w') as h:
        wr=csv.DictWriter(h,list(rows[0]));wr.writeheader();wr.writerows(rows)
old=base/'audit_xpeslv17'
common=base/'audit_1naw1e3u'
known={(r['task'],int(r["event"])):r for r in read(common/'same_ids.csv')}
events={(r['task'],int(r["event"])):r for r in read(old/'events.csv')}
helix={(r['task'],int(r["event"])):r for r in read(old/'transport.csv')}
assert len(known)==37 and len(events)==162
def keys(d):
    rows=read(d/"tracks.csv")
    return {(int(a['event']),int(a['id'])):a for a in rows if int(a['bc'])==0}
def dp(a,b): return math.remainder(float(a)-float(b),math.tau)
def daughter(line):
    assert len(line)==23
    legs={}
    for off in [15,19]:
        pid,x,y,z=line[off:off+4]
        q=1 if pid>0 else -1
        pt=math.hypot(x,y)
        legs[q]=dict(pid=int(pid),pt=pt,eta=math.asinh(z/pt),phi=math.atan2(y,x))
    return legs
def res(v,q,mode):
    if mode=="act" and int(v["status"]):return (math.nan,math.nan,math.nan)
    tag="" if mode=="act" else "0"
    return float(v['pt'+tag])/q['pt']-1,float(v['eta'+tag])-q['eta'],dp(v['phi'+tag],q['phi'])
def match(ds,tr,mode):
    a=[]
    for sign,q in ds.items():
        matches=[]
        for i,v in tr.items():
            if int(v["charge"])!=sign:continue
            r,e,f=res(v,q,mode)
            if abs(r)<.15 and abs(e)<.03 and abs(f)<.03:matches.append(i)
        a.append(matches)
    return {tuple(sorted(k)) for k in itertools.product(*a) if k[0]!=k[1]}
tracks={};block=[];allleg=[];allpair=[];cases=[]
measure={}
for task in tasks+['DATA']:
    d=new/task/'acts'
    orig=base/task/("first" if task in ("KS_JC","DATA") else "rest")
    assert (new/task/'acts.ok').is_file() and (d/'merge.csv').read_bytes()==(orig/'merge.csv').read_bytes(),task
    oldt=keys(orig); fresh=keys(d)
    shared=set(oldt)&set(fresh)
    assert set(z['event'] for z in read(orig/'tracked.csv'))==set(z['event']for z in read(d/'tracked.csv'))
    rows=read(d/'acts.csv')
    delta=lambda j:max(abs(float(fresh[p][j])-float(oldt[p][j])) for p in shared)
    same=sum(all(abs(float(fresh[p][j])-float(oldt[p][j]))<1e-6 for j in ['phi','pt','eta','charge']) for p in shared)
    sets=collections.defaultdict(dict);status=collections.Counter()
    for t in rows:
        seq=int(t['event']);sid=int(t['id']);r=fresh[seq,sid]
        assert t['bc']=='0' and all(abs(float(t[v+'0'])-float(r[v]))<1e-6 for v in ['pt','eta','phi'])
        assert sid not in sets[t['task'],seq]
        sets[t['task'],seq][sid]=t
        status[t['status']]+=1
    assert len(rows)==len(fresh)*(9 if task=='DATA' else 1)
    s=dict(task=task,old_bc0=len(oldt),replayed_bc0=len(fresh),identical=same,attempts=len(rows),ok=status['0'],make_fail=status['1'],prop_fail=status['2'],invalid=status['3'],excepted=status['4'],max_phi_diff=delta('phi'))
    print("INPUT",s)
    block.append(s)
    tracks[task]=sets
    measure[task]=fresh
write('tracking_checks.csv',block)
if any(v['old_bc0']!=v['identical'] or v['replayed_bc0']!=v['identical']for v in block):
    raise ValueError("Replay changes the tracks. Resolve IDs first.")
for task in tasks:
    truth=[list(map(float,r.split()))for r in (base/task/'truth.txt').read_text().splitlines()]
    for i,h in enumerate(read(base/'common/hosts_79516_00000.csv')):
        seq=int(h['event']);d=truth[i];ds=daughter(d)
        assert d[0]==i and events[task,seq]['slot']==str(i)
        sets=tracks[task][task,seq]
        raw=match(ds,sets,'raw');acts=match(ds,sets,'act')
        ctrl=match(ds,tracks['DATA'][task,seq],'act')
        assert int(bool(raw))==int(events[task,seq]['pair'])
        def silicon(pair):
            return all(int(measure[task][seq,j]['mvtx'])>0 and int(measure[task][seq,j]['intt'])>0 for j in pair)
        r=helix[task,seq]
        row=dict(task=task,event=seq,slot=i,truth_pt=math.hypot(d[6],d[7]),lxy=d[13],raw=int(bool(raw)),
                 helix=int(r["dca_pair"]),acts=int(bool(acts)),nacts=len(acts),acts_si=int(any(silicon(ab) for ab in acts)),
                 control=int(bool(ctrl)),kfp=int(r["kfp"]),final=int(r['selected']))
        cases.append(row)
        if (task,seq) not in known:continue
        a=known[task,seq]
        ab=tuple(sorted([int(a['pos_id']),int(a['neg_id'])]))
        klegs=[]
        for sign,tag in [(1,'pos'),(-1,'neg')]:
            j=int(a[tag+'_id']);v=sets[j];q=ds[sign]
            assert int(v['charge'])==sign
            r0,e0,f0=res(v,q,'raw');r1,e1,f1=res(v,q,'act')
            assert abs(f0-float(a[tag+'_track_dphi']))<1e-6
            k=.00299792458*1.3847841024398804*sign
            ph=math.atan2(q['pt']*math.sin(q['phi'])+k*d[9],q['pt']*math.cos(q['phi'])-k*d[10])
            df=dp(v['phi0'],ph)
            z=dict(task=task,event=seq,track=j,pdg=q["pid"],lxy=d[13],truth_pt=q['pt'],truth_phi=q['phi'],status=int(v['status']),has_vertex=int(v["has_vertex"]),
                  path_cm=float(v['path_cm']),dxy=float(v['dxy']),dz=float(v['dz']),raw_dpt=r0,raw_deta=e0,raw_dphi=f0,helix_dphi=df,acts_dpt=r1,acts_deta=e1,acts_dphi=f1,kfp_dphi=float(a[tag+'_kfp_dphi']),final=int(a['passed']))
            klegs.append(z);allleg.append(z)
        p=dict(task=task,event=seq,lxy=d[13],final=int(a['passed']),raw_same=int(ab in raw),acts_same=int(ab in acts),status_ok=int(all(x['status']==0 for x in klegs)))
        for k in ('raw_dphi','helix_dphi','acts_dphi','acts_deta','acts_dpt','kfp_dphi'):
            p[k]=max(abs(x[k]) for x in klegs) if p["status_ok"] or not k.startswith('acts') else math.nan
        p['helix_same']=int(p['helix_dphi']<.03)
        allpair.append(p)
assert (len(cases),len(allpair),len(allleg))==(162,37,74)
write('all_probes.csv',cases);write('same_pairs.csv',allpair);write('same_legs.csv',allleg)
for label,cut in [('all',lambda z:True),('long',lambda z:z['lxy']>4.5),('short',lambda z:z['lxy']<=4.5),('final',lambda z:z['final'])]:
    t=[a for a in cases if cut(a)];p=[a for a in allpair if cut(a)]
    print("COUNTS",label,len(t),{k:sum(j[k] for j in t)for k in ('raw','helix','acts','nacts','acts_si','control','kfp','final')})
    print("SAME",label,len(p),{k:sum(j[k] for j in p)for k in ('raw_same','helix_same','acts_same','status_ok')})
    print("MEDIAN",label,[round(statistics.median(j[k] for j in p if math.isfinite(j[k])),7)for k in ('raw_dphi','helix_dphi','acts_dphi','kfp_dphi')])
print('MISSING',[r for r in allpair if not r['acts_same']][:4])
print('Event 937',[r for r in allleg if r['task']=='AL_PCm' and r['event']==937])
print('CHANGES',collections.Counter((z['helix'],z['acts']) for z in cases))
print('STATUS',sum(z['attempts']for z in block),sum(z['ok']for z in block))
