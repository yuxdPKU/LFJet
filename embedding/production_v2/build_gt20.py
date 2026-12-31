"""Build a separate JC-only >20 frozen campaign from the published four-bin sources."""
import json,sys,shutil
from pathlib import Path as P
src=P(__file__).resolve().parent
dst=P(sys.argv[1]).resolve()
assert dst!=src and dst.name=='lfp2_20261231_gt20jc'
bins=['0.5-0.8','0.8-1.1','1.1-1.4','1.4-1.8','1.8-2.2','2.2-3','3-4','4-5']
K=[96,96,96,96,96,128,160,288]
L=[192,128,128,128,160,224,320,1184]
assert sum(L)==2464 and sum(K)+2*sum(L)==5984
changes={
'plan.py':[
("jets=['5-7','7-10','10-15','15-20']","jets=['gt20']"),
('len(src)==96','len(src)==8'),
('strata=[]','strata=[dict(bin=i,n=0,draw=0,codes=[]) for i in range(4)]'),
('enumerate(jets):','enumerate(jets,4):'),
("['JC','PC+','PC-']:","['JC']:"),
('389056','2464'),('1555936','5984'),
('500000000+i','900000000+i'),('600000000+10*i','1200000000+10*i'),
("uid='u'+run","uid='u4'+run"),
("stage='P2'","stage='P2GT20'"),
("rows=read(hs/'units.csv');c=Counter()", """rows=read(hs/'units.csv');c=Counter()
  old=read(root.parent/'lfp2_20261231_r1'/'hosts'/run/'selected.csv')
  assert all(float(x['jet_pt'])<=20 for x in old)
  previous={int(x['event']) for x in old}"""),
("key=(run,r['event']);", """assert int(r['event']) not in previous and float(r['jet_pt'])>20 and r['cohort'] in ('ab','b')
   key=(run,r['event']);""")],
'select.cc':[('if(b==4)continue;','require(counts.size()==5,"Expected five host strata");')],
'select_hosts.py':[('range(4)','[4]'),("[5,7,10,15][j]<float(h['jet_pt'])<=[7,10,15,20][j]","20<float(h['jet_pt']) and math.isfinite(float(h['jet_pt']))"),("stage='Full2'","stage='Full2GT20'")],
'fleet.py':[('1555936','5984')],
'verify.py':[('jet_pt=8','jet_pt=22')]}
for f in src.iterdir():
 if f.suffix not in ['.sh','.py','.cc'] or f.name==P(__file__).name:continue
 t=f.read_text()
 for a,b in changes.get(f.name,[]):
  assert a in t,a
  t=t.replace(a,b)
 if f.suffix=='.py':compile(t,f.name,'exec')
 out=dst/f.name
 assert not out.exists()
 out.write_text(t)
 shutil.copymode(f,out)
(dst/'targets.conf').write_text(json.dumps([['gt20',p,'JC',k,l,l] for p,k,l in zip(bins,K,L)]))

