#!/usr/bin/env python3
"""Read back A/B/C by host, slot and charge. Cross-check masks, hit digests, ACTS and V0 candidates."""
from study import *
from collections import Counter,defaultdict
import ROOT as R
import statistics,tempfile,math,itertools
R.gROOT.SetBatch(True);R.gErrorIgnoreLevel=R.kError
os.umask(0o077)
out=P(tempfile.mkdtemp(prefix='qa_',dir=root));print('Results',out,flush=True)
def save(name,data):
    if not data:return
    with (out/name).open('x')as f:
        wr=csv.DictWriter(f,list(data[0]));wr.writeheader();wr.writerows(data)
def delta(v):return math.remainder(v,2*math.pi)
def getpair(q,x):
    sign,px,py,pz=x
    pt=math.hypot(px,py)
    return (q['charge']*sign>0 and q['bc']==0 and abs(q['pt']/pt-1)<.15 and
            abs(q['eta']-math.asinh(pz/pt))<.03 and abs(delta(q['phi']-math.atan2(py,px)))<.03)
def si(q):return q['mvtx']>=1 and q['intt']>=1
def signals(p,tracks):
    rows=defaultdict(list);allrows=[]
    actual=dict(re.findall(r'KFParticle_sPHENIX object (pipi|ppi)_reco finished. Number of candidates: (\d+)',(p/'reco.log').read_text(errors='ignore')))
    for ch,m in [('pipi','K_S0'),('ppi','Lambda0')]:
        nt=list((p/(ch+'_reco')).glob('**/output*.root'))
        if not nt:
            assert actual.get(ch)=='0',(p,ch,actual)
            empty.append((p.name,ch))
            continue
        assert len(nt)==1
        g=R.TFile.Open(str(nt[0]));assert g and not g.IsZombie() and not g.TestBit(R.TFile.kRecovered)
        t=g.Get('DecayTree')
        if not t:
            assert actual.get(ch)=='0',(p,ch,actual)
            empty.append((p.name,ch));g.Close();continue
        assert int(actual[ch])==t.GetEntries(),(p,ch,actual,t.GetEntries())
        for ev in t:
            def get(name):return t.GetBranch(name).GetListOfLeaves().At(0).GetValue()
            event=int(ev.eventNumber);legs=[]
            for j in ('1','2'):
                def field(k):return get('track_'+j+'_'+k)
                leg=dict(pt=field('pT'),eta=field('pseudorapidity'),phi=field('phi'),charge=field('charge'),
                         bc=field('bunch_crossing'),id=int(field('track_ID')),pdg=int(field('PDG_ID')),
                         mvtx=field('MVTX_nHits'),intt=field('INTT_nHits'))
                assert (event,leg['id']) in tracks
                legs.append(leg)
            ids=tuple(sorted(v['id']for v in legs))
            q=dict(pt=get(m+'_pT'),phi=get(m+'_phi'),eta=get(m+'_pseudorapidity'),mass=get(m+'_mass'),pvz=float(ev.primary_vertex_z))
            protons=[v['pdg'] for v in legs if abs(v['pdg'])==2212]
            species=310 if ch=='pipi' else 3122 if protons==[2212] else -3122 if protons==[-2212] else 0
            rows[event].append((species,ids,legs,q))
            allrows.append((event,species,*ids,*[round(x,7) for x in q.values()]))
        g.Close()
    return rows,sorted(allrows)
def inspect(p,tag,hosts):
    def trk(z):
        return {k:float(z[k])for k in ('charge','pt','eta','phi','bc','mvtx','intt','tpc')}
    tracks={(int(z['event']),int(z['id'])):trk(z)for z in read(p/'tracks.csv')}
    ac=defaultdict(dict);fail=0
    for v in read(p/'acts.csv'):
        if int(v['status']):fail+=1;continue
        event=int(v['event']);tid=int(v['id'])
        q=tracks[event,tid].copy()
        q.update({k:float(v[k]) for k in ['pt','eta','phi']})
        ac[v['task'],event][tid]=q
    cands,raw=signals(p,tracks)
    data={}
    for sp in (names if tag=='DATA'else [tag]):
        for h in hosts:
            i=lookup[h['event']];ev=int(h['event'])
            a=truth[sp][i]
            q=ac[sp,ev]
            legs=[[j for j,v in q.items() if getpair(v,a[k:k+4])] for k in [15,19]]
            pairs={tuple(sorted((u,v))) for u,v in itertools.product(*legs)if u!=v}
            silicon={t for t in pairs if all(si(q[j])for j in t)}
            compatible=selected=linked=0
            for pid,idx,d,cand in cands[ev]:
                if pid!=a[1]or idx[0]==idx[1] or d[0]['charge']*d[1]['charge']>=0:continue
                if not all(any(getpair(v,a[j:j+4]) for j in [15,19])for v in d):continue
                compatible=1
                if not all(si(v)for v in d):continue
                if not (abs(cand['pvz'])<10 and abs(cand['eta'])<1.1 and math.isfinite(cand['mass']) and math.isfinite(cand['phi'])):continue
                if not any(lo<cand['pt']<hi for lo,hi in zip(edges,edges[1:])):continue
                ax=h[dict(JC='phi',PCp='pc_plus',PCm='pc_minus')[sp.split('_')[1]]]
                if math.hypot(cand['eta']-float(h['eta']),delta(cand['phi']-float(ax)))>=.4:continue
                selected=1;linked|=int(idx in silicon)
            data[sp,ev]=dict(slot=i,segment=int(h['segment']),event=ev,task=sp,control=int(tag=='DATA'),pair=int(bool(pairs)),silicon=int(bool(silicon)),kfp=compatible,final=selected,linked=linked,pair_ids=str(sorted(pairs)))
    return data,raw,dict(track_count=len(tracks),n_acts_fail=fail,kfp_rows=len(raw))
def tm(p):
    txt=(p/'timing.txt').read_text()
    get=lambda k:float(re.search(k+r'.*?:\s*([\d.]+)\s*$',txt,re.M)[1])
    elapsed=re.search('Elapsed .*?: ([0-9.:]+)',txt)[1].split(':')
    timing=re.search(r'IO20 bytes (\d+) calls (\d+)',(p/'reco.log').read_text(errors='ignore'))
    return dict(bytes_read=int(timing[1]) if timing else -1,read_calls=int(timing[2]) if timing else -1,wall=sum(float(k)*60**i for i,k in enumerate(reversed(elapsed))),cpu=get('User time')+get('System time'),rss_kb=int(get('Maximum resident')),fs_in=int(get('File system inputs')))
def compare(p,q,field):
    return int((p/field).read_bytes()==(q/field).read_bytes())

diff=defaultdict(list)
counts=Counter()
exception_cases=[]
def checkdif(x,y,mode,left,right):
    def load(p,field,ks):
        return {tuple(v[k]for k in ks):v for v in read(p/(field+'.csv'))}
    def stats(field,keys,disc,cont):
        a=load(x,field,keys);b=load(y,field,keys)
        pref=mode+'_'+field+'_'
        counts[pref+'left']+=len(a);counts[pref+'right']+=len(b)
        counts[pref+'different_keys']+=len(a.keys()^b.keys())
        for key in a.keys()&b.keys():
            u=a[key];v=b[key]
            if any(u[j]!=v[j] for j in disc):counts[pref+'discrete']+=1
            if u.get('status','0')!='0' or v.get('status','0')!='0':continue
            for j in cont:
                a1,b1=map(float,[u[j],v[j]])
                dif=abs(delta(a1-b1))if j=='phi'else abs(a1-b1)
                if j=='pt':dif/=max(abs(a1),1e-9)
                diff[pref+j].append(dif)
    stats('tracks',['event','id'],['charge','bc','mvtx','intt','tpc'],['pt','eta','phi'])
    stats('acts',['task','event','id'],['charge','status'],['pt','eta','phi'])
    stats('selected_pv',['event'],[],['z'])
    keys1=Counter(z[:4] for z in left[1]);keys2=Counter(z[:4] for z in right[1])
    counts[mode+'_candidate_ids_changed']+=sum((keys1-keys2).values())+sum((keys2-keys1).values())
    if keys1==keys2:
        for u,v in zip(left[1],right[1]):
            for j,name in enumerate(['pt','eta','phi','mass','pvz'],4):
                diff[mode+'_candidate_'+name].append(abs(delta(u[j]-v[j])) if name=='phi' else abs(u[j]-v[j]))
    if keys1!=keys2 or left[0]!=right[0]:
        exception_cases.append(dict(path=str(y.name),comparison=mode,old=str(keys1-keys2),new=str(keys2-keys1),different_match=left[0]!=right[0]))

names=json.loads((root/'tasks.json').read_text())
truth={k:[list(map(float,x.split()))for x in (root/k/'truth.txt').read_text().splitlines()] for k in names}
edges=json.loads((root/'common/metadata.json').read_text())['edges']
lookup={h['event']:i for i,h in enumerate(read(cases))}
rows=[];outrec=[];empty=[]
modes=sys.argv[1]
for s in folders:
    if len(sys.argv)>2 and int(s.name[1:])not in map(int,sys.argv[2:]):continue
    hosts=json.loads((s/'targets.json').read_text())
    for tag in names+['DATA']:
        results={}
        for mode in modes:
            p=root/(mode+'_'+s.name+'_'+tag)
            assert (p/'acts.csv').exists()and 'Finished' in (p/'reco.log').read_text(errors='ignore'),p
            merged=read(p/'merge.csv')
            assert len(merged)==len(hosts)
            for z,h in zip(merged,hosts):
                assert z['seq']==h['event'] and z['entry']==h['raw_entry'] and z['bco']==h['bco'] and int(z['slot'])==lookup[h['event']]
            if tag!='DATA':assert (p/'sim.root').samefile(root/tag/'sim.root')
            file=R.TFile.Open(str(p/'pairs.root'))
            assert file and not file.IsZombie() and not file.TestBit(R.TFile.kRecovered)
            tree=file.Get("pairs")
            assert tree.GetEntries()==len(merged)
            for i,entry in enumerate(tree):
                assert int(entry.seq)==int(merged[i]['seq']) and int(entry.isim)==int(merged[i]['slot']) and int(entry.xing)==0
            file.Close()
            results[mode]=inspect(p,tag,hosts)
            for r in results[mode][0].values():outrec.append(dict(mode=mode,**r))
            q=root/(modes[0]+'_'+s.name+'_'+tag)
            if mode!=modes[0]:checkdif(q,p,'A'+mode,results[modes[0]],results[mode])
            if mode=='C' and 'B' in modes:checkdif(root/('B_'+s.name+'_'+tag),p,'BC',results['B'],results['C'])
            same={name:compare(p,q,name+'.csv') for name in ['merge','hit_keys','tracks','tracked','acts','selected_pv']}
            rows.append(dict(mode=mode,segment=s.name,task=tag,**tm(p),**results[mode][2],**same,
                             same_as_B=int(mode=='C' and 'B' in modes and all(compare(p,root/('B_'+s.name+'_'+tag),nm+'.csv') for nm in ['merge','hit_keys','tracks','tracked','acts','selected_pv']) and results[mode][0:2]==results['B'][0:2]),kfp_equal=int(results[mode][1]==results[modes[0]][1]),match_equal=int(results[mode][0]==results[modes[0]][0])))
def describe(z):
    a=sorted(z)
    return dict(n=len(a),median=statistics.median(a),p99=a[int(.99*(len(a)-1))],maximum=max(a),nonfinite=sum(not math.isfinite(b) for b in a))
(out/'deltas.json').write_text(json.dumps(dict(counts=counts,stats={k:describe(v) for k,v in diff.items()},exceptions=exception_cases),indent=1))
prep=[dict(segment=s.name,**tm(root/('snapshot_'+s.name))) for s in folders]
save('preparation.csv',prep)
save('checks.csv',rows);save('probes.csv',outrec)
(out/'absent.json').write_text(json.dumps(empty))
for m in modes:
    sub=[x for x in rows if x['mode']==m]
    print('COMPARE',m,len(sub),{k:sum(x[k]for x in sub)for k in ['merge','hit_keys','tracks','tracked','acts','selected_pv','kfp_equal','match_equal']})
    print('TIME',m,{k:round(sum(x[k]for x in sub),2) for k in ('cpu','wall','fs_in')},'peak',max(x['rss_kb']for x in sub))
    for ctrl in (0,1):
        items=[x for x in outrec if x['mode']==m and x['control']==ctrl]
        print(m,'control',ctrl,len(items),{k:sum(x[k] for x in items)for k in ['pair','silicon','kfp','final','linked']})
print('Missing channel outputs',len(empty))
