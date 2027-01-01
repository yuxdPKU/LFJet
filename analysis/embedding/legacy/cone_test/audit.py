#!/usr/bin/env python3
"""Validate event identity, hit masking, track pairs and selected KFParticle candidates."""
from pathlib import Path
import collections,csv,math,json,sys,os,itertools,statistics,tempfile
import ROOT as R
from check_truth import check
R.gROOT.SetBatch(True)
for lib in ['libg4dst','libtrack_io']:R.gSystem.Load(lib)
R.gErrorIgnoreLevel=R.kError
root=Path(sys.argv[1]).resolve()
os.umask(0o077)
out=Path(tempfile.mkdtemp(prefix="audit_",dir=root))
print('Audit',out,flush=True)
check(root)
tasks=json.loads((root/'tasks.json').read_text())
plan=json.loads((root/'plan.json').read_text())
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(file,data):
    with (out/file).open('w') as f:
        writer=csv.DictWriter(f,list(data[0]))
        writer.writeheader();writer.writerows(data)
def verify(p):
    f=R.TFile.Open(str(p));assert f and not f.IsZombie() and not f.TestBit(R.TFile.kRecovered),p
    return f
hosts=read(root/'common/hosts_79516_00000.csv')
ids={int(h['event']) for h in hosts}
assert len(ids)==18
def angle(x):return math.remainder(x,2*math.pi)
def like(x,d,scale=1.):
    # Only the association window comes from the reference matching benchmark.
    return x['q']==d['q'] and abs(x['pt']/d['pt']-1)<.15*scale and abs(x['eta']-d['eta'])<.03*scale and abs(angle(x['phi']-d['phi']))<.03*scale
def has_si(z):return z['mvtx']>0 and z['intt']>0
def tracks(p):
    mapping=collections.defaultdict(dict)
    for t in read(p/'tracks.csv'):
        seq=int(t['event']); i=int(t['id'])
        assert seq in ids and i not in mapping[seq]
        a={k:float(t[k])for k in ['pt','eta','phi','mvtx','intt','tpc','bc']}
        mapping[seq][i]=dict(**a,q=int(t['charge']))
    snap=read(p/'tracked.csv')
    assert len(snap)==len({int(z['event']) for z in snap})
    for ev in snap:
        assert int(ev['event']) in ids and int(ev['tracks'])==len(mapping[int(ev['event'])])
    return mapping
def candidates(p,tr,channel):
    pairs=collections.defaultdict(list)
    path=list((p/(channel+'_reco')).glob('output*.root'))
    if not path:
        print("Missing candidate file",p.name,p.parent.name,channel,flush=True)
        return pairs
    assert len(path)==1
    g=verify(path[0]);tree=g.Get("DecayTree");assert tree,path
    title='K_S0' if channel=='pipi' else 'Lambda0'
    for ev in tree:
        seq=int(ev.eventNumber)
        assert int(ev.runNumber)==79516 and seq in ids
        legs=[]
        for j in [1,2]:
            def get(n):
                b=tree.GetBranch('track_'+str(j)+'_'+n)
                return b.GetListOfLeaves().At(0).GetValue()
            z=dict(pt=get('pT'),eta=get('pseudorapidity'),phi=get('phi'),bc=get('bunch_crossing'),
               q=int(get('charge')),mvtx=get('MVTX_nHits'),intt=get('INTT_nHits'),tpc=get('TPC_nHits'),
               id=int(get('track_ID')),pdg=int(get('PDG_ID')))
            assert z['id'] in tr[seq],(p.name,p.parent.name,seq,z)
            legs.append(z)
        assert legs[0]['id']!=legs[1]['id']
        if legs[0]['q']*legs[1]['q']>=0:continue
        protons=[t['pdg'] for t in legs if abs(t['pdg'])==2212]
        pid=310 if channel=='pipi' else (3122 if protons==[2212] else -3122 if protons==[-2212] else 0)
        get=lambda n:float(getattr(ev,title+'_'+n))
        pairs[seq].append(dict(pid=pid,pt=get('pT'),eta=get('pseudorapidity'),phi=get('phi'),mass=get('mass'),z=float(ev.primary_vertex_z),legs=legs))
    g.Close()
    return pairs
def observations(key):
    stage="first" if key in ('DATA','KS_JC') else "rest"
    path=root/key/stage
    assert (root/key/(stage+'.ok')).exists(),key
    log=(path/'reco.log').read_text(errors='ignore')
    assert 'TPC dead pads 21138' in log and 'EMBMERGE2 events 998 ' in log and 'INTT event memory 30' in log,key
    rows=read(path/'merge.csv')
    assert len(rows)==18
    if key!='DATA':
        f=verify(root/key/'sim.root')
        t=f.Get("T");assert t.GetEntries()==18 and t.GetBranch("DST#TRKR#TRKR_HITSET")
        f.Close()
    g=verify(path/'pairs.root')
    ft=g.Get('pairs')
    assert ft.GetEntries()==len(rows)
    for i,r in enumerate(ft):
        a,h=rows[i],hosts[i]
        assert r.seq==int(a['seq'])==int(h['event']) and r.isim==int(a['slot'])==i and r.xing==0
        assert h['bco']==a['bco'] and h['combined_entry']==a['entry']
        assert int(a['intt_dead'])==len(a['mask_keys'].split('|'))-1
        if key=='DATA':
            assert all(int(a[k])==0 for k in ['mvtx','intt','tpc','other','overlap'])
        else:assert baseline['merge'][i]['mask_keys']==a['mask_keys']
    g.Close()
    tr=tracks(path);pvs={int(r['event']):float(r['z']) for r in read(path/'selected_pv.csv')}
    assert set(pvs)<=ids
    reco={k:candidates(path,tr,k) for k in ['pipi','ppi']}
    print(key,'host/track/pv',len(rows),len(tr),len(pvs),'KFP rows',*[sum(map(len,m.values())) for m in reco.values()],flush=True)
    return dict(merge=rows,tracks=tr,pvs=pvs,reco=reco)
def targets(line):
    legs={}
    for offset in [15,19]:
        pid,x,y,z=line[offset:offset+4];p=math.hypot(x,y);q=1 if pid>0 else -1
        legs[q]=dict(pt=p,eta=math.asinh(z/p),phi=math.atan2(y,x),q=q)
    return legs
def calculate(obs,seq,dau,pid,cone,h,scale=1.):
    tr=obs['tracks'].get(seq,{})
    hits=[[i for i,a in tr.items() if a['bc']==0 and like(a,z,scale)] for z in dau.values()]
    ps={tuple(sorted(ab))for ab in itertools.product(*hits) if ab[0]!=ab[1]}
    si={p for p in ps if all(has_si(tr[j])for j in p)}
    byid=compatible=selected=offline=signals=consistent=anysi=inside=False
    mass=pt=eta=dr=None;chan='pipi' if pid==310 else 'ppi'
    edges=[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]
    for cand in obs['reco'][chan].get(seq,[]):
        a=cand['legs'];pair=tuple(sorted(z['id']for z in a))
        if cand['pid']!=pid or any(z['bc']!=0 for z in a):continue
        byid|=pair in ps
        if not all(like(z,dau[z['q']],scale) for z in a):continue
        compatible=True
        if not (abs(cand['z'])<10 and abs(cand['eta'])<1.1 and math.isfinite(cand['phi']) and math.isfinite(cand['mass'])
                and any(lo<cand['pt']<hi for lo,hi in zip(edges,edges[1:]))):continue
        offline=True
        if not all(has_si(z) for z in a): continue
        anysi=True
        dist=math.hypot(cand['eta']-float(h['eta']),angle(cand['phi']-float(h[cone])))
        if dist>=.4:continue
        selected=True
        if mass is None:mass,pt,eta,dr=cand['mass'],cand['pt'],cand['eta'],dist
        consistent|=pair in ps
        signals|=pair in si
    return dict(pair=int(bool(ps)),si=int(bool(si)),id_kfp=int(byid),kfp=int(compatible),offline=int(offline),si_kfp=int(anysi),same_cone=int(selected),linked=int(consistent),cumulative=int(signals),mass=mass,reco_pt=pt,reco_eta=eta,reco_dr=dr)

baseline=observations('DATA')
summary=[];records=[]
for task in tasks:
    obs=observations(task)
    cone={'JC':'phi','PCp':'pc_plus_phi','PCm':'pc_minus_phi'}[task.split('_')[1]]
    truth=[list(map(float,j.split()))for j in (root/task/'truth.txt').read_text().splitlines()]
    for i,(h,a,r) in enumerate(zip(hosts,truth,obs['merge'])):
        seq=int(h['event']);dau=targets(a);pid=int(a[1])
        score=calculate(obs,seq,dau,pid,cone,h)
        ctrl=calculate(baseline,seq,dau,pid,cone,h)
        row=dict(task=task,slot=i,event=seq,jet_pt=h['pt'],bit12=int(h['bit12']),true_pt=math.hypot(*a[6:8]),true_eta=math.asinh(a[8]/math.hypot(*a[6:8])),lxy=a[13],
                late=int(a[13]>4.5),radius=math.hypot(*a[9:11]),mvtx=int(r['mvtx']),intt=int(r['intt']),tpc=int(r['tpc']),overlap=int(r['overlap']),
                hits=int(sum(int(r[z]) for z in ('intt','mvtx','tpc','other'))>0),
                tracked=int(seq in obs['tracks']),pv=int(seq in obs['pvs']),pv_delta_z=obs['pvs'][seq]-float(h['z']) if seq in obs['pvs'] else None,**score)
        row.update({'control_'+k:ctrl[k] for k in ('pair','si','kfp','same_cone','cumulative')})
        records.append(row)
    group=records[-18:]
    summary.append(dict(task=task,injected=len(group),**{key:sum(x[key] for x in group)for key in
        ('hits','tracked','pv','pair','si','id_kfp','kfp','offline','si_kfp','same_cone','linked','cumulative','control_pair','control_si','control_kfp','control_same_cone','late')}))
assert len(records)==162
save('events.csv',records)
save('summary.csv',summary)
print((out/'summary.csv').read_text())
for label,test in [('all',lambda z:True),('short',lambda z:not z['late']),('late',lambda z:z['late']),('above10',lambda z:float(z['jet_pt'])>10),('no_bit12',lambda z:not z['bit12'])]:
    group=[z for z in records if test(z)]
    print(label,len(group),{key:sum(x[key] for x in group) for key in list(summary[0])[2:-1]})
print('Data-only PV',len(baseline['pvs']),'max dz',max(abs(baseline['pvs'].get(int(h['event']),999)-float(h['z']))for h in hosts))
print('Simulation PV delta cm >0.1',sum(r['pv'] and abs(r["pv_delta_z"])>.1 for r in records))
print('Pass examples',[(z["task"],z['event'],z['mass']) for z in records if z['same_cone']][:7])
