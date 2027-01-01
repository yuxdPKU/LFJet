import numpy as np,uproot,os,csv
from pathlib import Path
from collections import defaultdict
z=defaultdict(lambda:np.zeros(6)); guard=defaultdict(lambda:np.zeros(3))
for f in sorted(Path(os.environ['LF_ROOTS']).glob('responses_*.root')):
 with uproot.open(f) as u:
  w=u['weights'].arrays(library='np')
  q={(j,i,t):p for j,i,t,p in zip(w['jetbin'],w['ptbin'],w['task'],w['wp'])}
  for name in ['responses','pilot']:
   a=u[name].arrays('jetbin ptbin task control K recobin Pshort'.split(),library='np')
   for j,i,t,c,k,b,p in zip(*[a[n].tolist()for n in 'jetbin ptbin task control K recobin Pshort'.split()]):
    if c or not t.endswith('_JC'):continue
    if i==9:
     guard[j,t]+=np.array([1,k*(b==8),k*(b==9)])
    if not 1<=i<=8:continue
    e=q[j,i,t];z[j,i,t]+=np.array([1,k*(b==9),e,e*p*k*(b==9),e*p*k*(1<=b<=8),e*p*k*(b==0)])
with open('upperrow.csv','w') as f:
 w=csv.writer(f);w.writerow('jetbin truth task n out_n den to9 central to0'.split())
 for key,row in sorted(z.items()):w.writerow([*key,*row])
print(len(z),sum(v[1] for v in z.values()),sum(guard.values()))
