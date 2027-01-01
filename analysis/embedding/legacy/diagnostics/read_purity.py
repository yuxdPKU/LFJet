"""Export all selected JC candidates in the injected channel, including unmatched pairs."""
import ast,csv,tempfile,tarfile,math,hashlib,gzip,collections,os
from pathlib import Path as P
import ROOT as R
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
import sys
root=P(sys.argv[1])
os.umask(0o077)


edges=[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]
def extract(uid,temp):
    u=root/'units'/uid
    hosts={int(h['event']):h for h in csv.DictReader((u/'events.csv').open())}
    keep=collections.defaultdict(dict)
    for r in csv.DictReader((u/'responses.csv').open()):
        if r['control']=='0' and r['task'].endswith('_JC'):
            keep[r['task']][int(r['event'])]=set(map(tuple,ast.literal_eval(r['selected'])))
    records=[]
    with tarfile.open(u/'B.tar')as tf:
        names=tf.getnames()
        for tag,rows in keep.items():
            sp,co=tag.split('_')
            ch,m,lo,hi=('pipi','K_S0',.4,.6)if sp=='KS'else('ppi','Lambda0',1.09,1.14)
            fn=[n for n in names if n.split('/')[0].split('_',2)[-1]==tag and '/'+ch+'_reco/output' in n and n.endswith('.root')]
            if not fn and not any(rows.values()):continue
            assert len(fn)==1,(uid,tag,fn)
            temp.write_bytes(tf.extractfile(fn[0]).read())
            f=R.TFile.Open(str(temp));assert f and not f.IsZombie()
            t=f.Get('DecayTree')
            fields=['eventNumber','primary_vertex_z']+[m+'_'+x for x in ('mass','pT','phi','pseudorapidity')]+['track_'+j+'_'+x for j in '12'for x in ('PDG_ID','charge','track_ID','MVTX_nHits','INTT_nHits','bunch_crossing')]
            t.SetBranchStatus('*',0)
            for name in fields:t.SetBranchStatus(name,1)
            leaf={name:t.GetBranch(name).GetListOfLeaves().At(0) for name in fields}
            if not t:
                assert not any(rows.values());f.Close();continue
            for h in t:
                ev=int(h.eventNumber)
                if ev not in rows:continue
                def pair(k):return [int(leaf['track_'+j+'_'+k].GetValue()) for j in '12']
                pairid=tuple(sorted(pair('track_ID'))); hit=int(pairid in rows[ev])
                if sp!='KS'and [x for x in pair('PDG_ID')if abs(x)==2212]!=[2212 if sp=='L'else -2212]:continue
                if math.prod(pair('charge'))>=0 or any(pair('bunch_crossing'))or min(pair('MVTX_nHits')+pair('INTT_nHits'))<1 or not abs(h.primary_vertex_z)<10:continue
                mass,pt,phi,eta=[leaf[m+'_'+x].GetValue()for x in ('mass','pT','phi','pseudorapidity')]
                bins=[j for j in range(8)if edges[j]<pt<edges[j+1]]
                if not bins or abs(eta)>=1.1:continue
                host=hosts[ev]
                ax=float(host[{'JC':'phi','PCp':'pc_plus','PCm':'pc_minus'}[co]])
                if math.hypot(eta-float(host['eta']),math.remainder(phi-ax,2*math.pi))>=.4:continue
                if lo<=mass<hi:
                    records.append([hosts[ev]['run'],ev,tag,bins[0],mass,pt,eta,hit,*pairid])

            f.Close()
    return records
import io
units=(root/'units1.txt').read_text().splitlines()
assert len(units)==552
with tempfile.TemporaryDirectory()as tmp:
    fh=io.StringIO(); w=csv.writer(fh)
    w.writerow('run event task bin mass pt eta hit ida idb'.split())
    for uid in units:w.writerows(extract(uid,P(tmp)/'c.root'))
    with P(sys.argv[2]).open('xb') as out:out.write(gzip.compress(fh.getvalue().encode()))
