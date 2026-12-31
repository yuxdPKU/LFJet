"""Check one frozen reconstruction and its exact injection list."""
from study import *
import ROOT as R, math, itertools
from collections import defaultdict, Counter
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
empty=[]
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
        assert v['event'] in lookup and lookup[v['event']]==int(v['slot'])
        if int(v['status']):fail+=1;continue
        event=int(v['event']);tid=int(v['id'])
        q=tracks[event,tid].copy()
        q.update({k:float(v[k]) for k in ['pt','eta','phi']})
        ac[v['task'],event][tid]=q
    cands,raw=signals(p,tracks)
    data=[]
    for sp in (names if tag=='DATA' else [tag]):
        for h in hosts:
            ev=int(h['event']); i=lookup[h['event']]
            z=probes[sp,ev];a=truth[sp][i];q=ac[sp,ev]
            assert z['slot']==i and int(z['bco'])==int(h['bco']) and a[14]>0
            legs=[[j for j,v in q.items() if getpair(v,a[k:k+4])] for k in [15,19]]
            pairs={tuple(sorted((u,v))) for u,v in itertools.product(*legs)if u!=v}
            silicon={t for t in pairs if all(si(q[j])for j in t)}
            kset=set();ref=set();dif=[]; linked=[]
            for pid,idx,d,cand in cands[ev]:
                if pid!=a[1] or idx[0]==idx[1] or d[0]['charge']*d[1]['charge']>=0:continue
                if not all(si(v) and v['bc']==0 for v in d):continue
                if not (abs(cand['pvz'])<10 and abs(cand['eta'])<1.1 and math.isfinite(cand['mass']) and math.isfinite(cand['phi'])):continue
                if not math.isfinite(cand['pt']):continue
                ax=h[dict(JC='phi',PCp='pc_plus',PCm='pc_minus')[sp.split('_')[1]]]
                if math.hypot(cand['eta']-float(h['eta']),delta(cand['phi']-float(ax)))>=.4:continue
                ib=next((i for i,(lo,hi)in enumerate(zip(edges,edges[1:]))if lo<cand['pt']<hi),-1)
                fit=(.4<=cand['mass']<.6) if pid==310 else (1.1<=cand['mass']<1.135)
                if idx in silicon:
                    linked.append((ib,int(fit),cand['pt'],cand['mass'],idx))
                if ib<0 or not fit:continue
                if idx in silicon:kset.add(idx)
                if all(any(getpair(v,a[j:j+4]) for j in [15,19])for v in d):
                    ref.add(idx)
                    for v in d:
                        t=v['id']
                        if t in q:
                            j=15 if a[15]*v['charge']>0 else 19
                            _,x,y,zz=a[j:j+4];pt=math.hypot(x,y)
                            dif.append([t,q[t]['pt']/pt-1,q[t]['eta']-math.asinh(zz/pt),delta(q[t]['phi']-math.atan2(y,x))])
            best=sorted(linked,key=lambda l:(not(l[1] and l[0]>=0),not l[1],abs(l[3]-(.497611 if a[1]==310 else 1.115683)),l[4]))
            pick=best[0] if best else (-1,0,'','',())
            assert bool(kset)==bool(pick[0]>=0 and pick[1])
            data.append(dict(jetbin=h["jetbin"],w=float(h['weight'])/cfg['prob'][sp][str(z['bin'])],psu=h['psu'],recobin=pick[0],fit_mass=pick[1],recopt=pick[2],mass=pick[3],linked=json.dumps(linked),run=run,unit=cfg["unit"],event=ev,segment=int(h['segment']),slot=i,batch=int(h['batch']),gt10=int(h['gt10']),jetpt=h['jet_pt'],task=sp,control=int(tag=='DATA'),pt=z['pt'],ptbin=z['bin'],eta=z['eta'],dr=z['dr'],Lxy=z['lxy'],Pshort=a[14],T=1,M=int(bool(pairs)),S=int(bool(silicon)),K=int(bool(kset)),KFP=int(bool(ref)),common=int(bool(kset&ref)),amb=int(len(pairs)>1),ids=str(sorted(pairs)),selected=str(sorted(kset)),ref=str(sorted(ref)),residuals=json.dumps(dif)))
    return data,(len(tracks),len(raw),fail)
def audit(b,only):
    global names,lookup,edges,truth,probes
    names=json.loads((b/'tasks.json').read_text())
    edges=json.loads((b/'common/metadata.json').read_text())['edges']
    truth={k:[list(map(float,x.split()))for x in (b/k/'truth.txt').read_text().splitlines()]for k in names}
    probes={(e['task'],e['event']):e for e in json.loads((b/'plan.json').read_text())}
    table=read(b/'common/selected.csv')
    lookup={h['event']:int(h['slot'])for h in table}
    assert len(lookup)==len(table) and len(probes)==len(names)*len(table)
    rows=[];qa=[]
    for segment in sorted({int(h['segment'])for h in table}):
        s=f's{segment:05d}'
        hosts=json.loads((root/s/'hosts.json').read_text())
        prep=root/('prep_'+s+'_DATA')
        keys=read(prep/'merge.csv')
        before=[x for x in (prep/'hit_keys.csv').read_text().splitlines() if ',before,' in x]
        assert len(before)==4*len(hosts)
        for tag in [only]:
            p=root/('B_'+s+'_'+tag)
            assert (p/'full.ok').exists(),p
            if tag!='DATA':assert (p/'sim.root').samefile(b/tag/'sim.root')
            merged=read(p/'merge.csv')
            assert len(merged)==len(hosts)==len(keys)
            assert before==[x for x in (p/'hit_keys.csv').read_text().splitlines() if ',before,' in x],p
            for h,z,k in zip(hosts,merged,keys):
                assert z['seq']==h['event'] and z['entry']==h['raw_entry'] and z['bco']==h['bco'] and int(z['slot'])==lookup[h['event']]
                assert all(z[v]==k[v]for v in ('seq','slot','entry','bco','mask_keys','intt_dead')),p
            f=R.TFile.Open(str(p/'pairs.root'))
            assert f and not f.IsZombie()and not f.TestBit(R.TFile.kRecovered)
            t=f.Get("pairs")
            assert t.GetEntries()==len(merged)
            for i,r in enumerate(t):assert int(r.seq)==int(merged[i]['seq']) and int(r.isim)==int(merged[i]['slot']) and int(r.xing)==0
            f.Close()
            data,stats=inspect(p,tag,hosts)
            rows.extend(data);qa.append([p.name,*stats])
    assert len(rows)==len({(r['event'],r['task'],r['control'])for r in rows})==(len(names) if only=='DATA' else 1)*len(table)
    with (b/'responses.csv').open('w') as f:
        wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
    (b/'checks.json').write_text(json.dumps(qa))
