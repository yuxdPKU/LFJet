from study import *
import ROOT as R
import math,tempfile
from collections import Counter
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
b=root/'reco'
q=b/'qa_init_yo5r5a5_'
rows=[v for v in read(q/'probes.csv') if v['mode']=='B' and v['control']=='0']
hosts=read(root/'common/selected.csv')
plan={(int(z['event']),z['task']):z for z in json.loads((root/'plan.json').read_text())}
tasks=json.loads((root/'tasks.json').read_text())
truth={t:[list(map(float,r.split())) for r in (root/t/'truth.txt').read_text().splitlines()] for t in tasks}
import ast
edges=json.loads((root/'common/metadata.json').read_text())['edges']
lookup={}
tot=Counter()
for v in rows:
 tag=v['task'];seg='s%05d'%int(v['segment']);seq=int(v['event']);j=int(v['slot']);h=hosts[j];s=plan[seq,tag];a=truth[tag][j]
 assert int(h['event'])==seq==s['event'] and a[:3]==[j,s['pid'],1]
 acc=int(all(abs(math.asinh(a[k+2]/math.hypot(*a[k:k+2])))<1.1 for k in (16,20)))
 key='B_'+seg+'_'+tag
 base=b if seg=='s15412' else b/('init_test' if key=='B_s18731_L_PCp' else 'init_all')
 p=base/key
 if key not in lookup:
    candidates=[]
    ch,m=('pipi','K_S0') if tag.startswith('KS_') else ('ppi','Lambda0')
    nt=list((p/(ch+'_reco')).glob('**/output*.root'))
    if nt:
        assert len(nt)==1
        f=R.TFile.Open(str(nt[0]));assert f and not f.IsZombie()
        t=f.Get('DecayTree')
        if t:
            for ev in t:
                def val(name):return t.GetBranch(name).GetListOfLeaves().At(0).GetValue()
                def leg(k):return [val('track_'+z+'_'+k) for z in ['1','2']]
                protons=[int(x)for x in leg('PDG_ID')if abs(x)==2212]
                pid=310 if ch=='pipi' else 3122 if protons==[2212]else -3122 if protons==[-2212]else 0
                if math.prod(leg('charge'))>=0 or any(leg('bunch_crossing')) or min(leg('MVTX_nHits')+leg('INTT_nHits'))<1:continue
                if not(abs(float(ev.primary_vertex_z))<10 and abs(val(m+'_pseudorapidity'))<1.1 and math.isfinite(val(m+'_mass')) and any(lo<val(m+'_pT')<hi for lo,hi in zip(edges,edges[1:]))):continue
                candidates.append((int(ev.eventNumber),pid,tuple(sorted(map(int,leg('track_ID')))),val(m+'_pseudorapidity'),val(m+'_phi')))
        f.Close()
    lookup[key]=candidates
 pairs=ast.literal_eval(v['pair_ids'])
 ax=float(h[dict(JC='phi',PCp='pc_plus',PCm='pc_minus')[tag.split('_')[1]]])
 k=int(any(e==seq and pid==s['pid']and ids in pairs and math.hypot(eta-float(h['eta']),math.remainder(phi-ax,2*math.pi))<.4 for e,pid,ids,eta,phi in lookup[key]))
 assert k<=int(v['silicon']) and k>=int(v['linked']),v
 v.update(A=acc,T=1,M=int(v['pair']),S=int(v['silicon']),K=k,bin_pt=s['bin'],lxy=s['lxy'],jet_gt10=int(float(h['jet_pt'])>10),multipair=int(len(pairs)>1))
out=P(tempfile.mkdtemp(prefix='stage_',dir=b))
with (out/'counts.csv').open('x')as g:
 wr=csv.DictWriter(g,rows[0]);wr.writeheader();wr.writerows(rows)
summary=[]
for field,by in [('all',lambda v:'all'),('species',lambda v:v['task'].split('_')[0]),('jet_gt10',lambda v:v['jet_gt10']),('lxy_ge_4p5',lambda v:int(v['lxy']>=4.5)),('bin',lambda v:v['bin_pt'])]:
 for label in sorted(set(map(by,rows))):
    group=[v for v in rows if by(v)==label]
    def sumof(k,ls):return sum(int(v[k])for v in ls)
    counts=[sumof(i,group) for i in ['T','A','M','S','K','final','linked','multipair']]
    ratios={}
    for x,y in [('A','T'),('M','T'),('S','M'),('K','S'),('K','M'),('K','T'),('final','T')]:
        den=sumof(y,group)
        if not den:continue
        f=sumof(x,group)/den
        gcount=Counter()
        for v in group:gcount[v['event']]+=int(v[x])-f*int(v[y])
        n=len(gcount)
        ratios[x+'/'+y]=[round(f*100,3),round(100*math.sqrt(sum(val**2 for val in gcount.values())*n/(n-1))/den,3) if 0<f<1 else None]
    summary.append([field,label,counts,ratios])
(out/'summary.json').write_text(json.dumps(summary,indent=1))
print('STAGE',out)
print(json.dumps(summary))