import math
from study import *
import ROOT as R
from collections import Counter
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
qa=root/'qa_a4tbkwuz'
eventlist=[r for r in read(qa/'probes.csv')if r['mode']=='A' and r['final']=='1'and r['linked']=='0']
for event in eventlist:
    h=read(root/'common/selected.csv')[int(event['slot'])]
    for mode in 'ABC':
        p=root/(mode+'_s'+event['segment'].zfill(5)+'_'+event['task'])
        t=[float(v)for v in (root/event['task']/'truth.txt').read_text().splitlines()[int(event['slot'])].split()]
        ac={(int(q['event']),int(q['id'])):q for q in read(p/'acts.csv')}
        f=R.TFile.Open(str(next((p/'ppi_reco').glob('*.root'))))
        tr=f.Get('DecayTree')
        for e in tr:
            if e.eventNumber!=int(event['event']):continue
            def get(j,k):return tr.GetBranch('track_'+str(j)+'_'+k).GetListOfLeaves().At(0).GetValue()
            vals=[]
            for j in (1,2):
                tid=int(get(j,'track_ID'));q=get(j,'charge')
                idx=15 if q*t[15]>0 else 19
                pt=math.hypot(t[idx+1],t[idx+2])
                eta=math.asinh(t[idx+3]/pt);phi=math.atan2(t[idx+2],t[idx+1])
                def dif(a,b,c):
                    return [round(a/pt-1,5),round(b-eta,5),round(math.remainder(c-phi,2*math.pi),5)]
                kfp=dif(get(j,'pT'),get(j,'pseudorapidity'),get(j,'phi'))
                obj=ac.get((int(event['event']),tid))
                if not obj:break
                calc=dif(*[float(obj[c]) for c in ['pt','eta','phi']])
                vals.append([tid,obj['status'],kfp,calc])
            if len(vals)==2 and all(abs(z[2][0])<.15 and abs(z[2][1])<.03 and abs(z[2][2])<.03 for z in vals):
                print(mode,event['event'],round(e.Lambda0_mass,6),vals)
        f.Close()
print('PVZ',len(read(root/'common/selected.csv')),sum(int(row['gt10'])for row in read(root/'common/selected.csv')))
for mode in 'ABC':
    for ctrl in [True,False]:
        n=Counter()
        for item in read(qa/'checks.csv'):
            if item['mode']!=mode or (item['task']=='DATA')!=ctrl:continue
            for v in read(root/(mode+'_'+item['segment']+'_'+item['task'])/'acts.csv'):n[v['status']]+=1
        print(mode,ctrl,n)
