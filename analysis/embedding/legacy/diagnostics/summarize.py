"""Count injected candidates in the signal windows and audit post-silicon losses."""
import csv, gzip, sys, math
from pathlib import Path
import numpy as np
root = Path(sys.argv[1])
with gzip.open(root/'selected_diag.csv.gz','rt') as f:
    records = list(csv.DictReader(f))
with gzip.open(root/'emb.csv.gz','rt') as f:
    candidates = list(csv.DictReader(f))
key = lambda t: (t['run'],t['event'],t['task'])
ref = {key(t) for t in candidates if int(t['hit'])}
assert ref == {key(t) for t in records if int(t['window'])}
assert len(records) == len(set(map(key, records)))
assert all(int(t['saved']) >= int(t['selected']) >= int(t['window']) for t in records)
with (root/'purity.csv').open('x') as f:
    writer=csv.writer(f)
    writer.writerow('baryon axis bin low high all matched other purity lower_error upper_error'.split())
    for s in (0,1):
        lo,hi=(1.110,1.122) if s else (0.475,0.512)
        rows=[x for x in candidates if int(x['task']!='KS_JC')==s and lo<float(x['mass'])<hi]
        for axis,edges in [('pt',[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]),('eta',np.linspace(-1.1,1.1,12))]:
            for i,(a,b) in enumerate(zip(edges,edges[1:])):
                v=[x for x in rows if a<=float(x[axis])<b]
                m=sum(int(x['hit']) for x in v)
                n=len(v)
                if not n:
                    writer.writerow([s,axis,i,a,b,0,0,0,None,None,None])
                    continue
                r=m/n
                center=(m+.5)/(n+1)
                half=math.sqrt(n*r*(1-r)+.25)/(n+1)
                writer.writerow([s,axis,i,a,b,n,m,n-m,r,r-center+half,center+half-r])
out=[]
for sp in [0,1]:
 for i in range(8):
  sub=[t for t in records if int(t['ptbin'])==i and (t['task']!='KS_JC')==sp]
  above=[x for x in sub if float(x['projected_dca'])>=.05]
  row={'species':['KS','LambdaSum'][sp],'bin':i,'S':len(sub)}
  for v in ['tpc20','saved','selected','window']:row[v]=sum(int(x[v])for x in sub)
  for v in ['opening','projected_dca','Lxy','minpt']:row['median_'+v]=np.median([float(x[v])for x in sub])
  row['above']=len(above);row['above_pass']=sum(int(x['window'])for x in above)
  row['below_pass']=row['window']-row['above_pass']
  row['raw_eff']=row['window']/row['S'];row['high_fraction']=row['above']/row['S']
  row['high_eff']=row['above_pass']/row['above']
  row['low_eff']=row['below_pass']/(row['S']-row['above'])
  out.append(row)
 for k in ['high_fraction','high_eff','raw_eff']:print(sp,k,[round(z[k],3)for z in out[-8:]])
 a,b=out[-8],out[-1]
 mix=(b['high_fraction']-a['high_fraction'])*.5*(a['high_eff']+b['high_eff']-a['low_eff']-b['low_eff'])
 print('change and composition pp',100*(b['raw_eff']-a['raw_eff']),mix*100,mix/(b['raw_eff']-a['raw_eff']))
with (root/'selection_check.csv').open('x')as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
