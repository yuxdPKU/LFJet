from pathlib import Path
import random,csv,json,ROOT,os
os.umask(0o077)
w=Path.cwd()
f=ROOT.TFile.Open(str(w/'out/jet_hosts_ana591_5h7fb8hj/hosts_79516.root'))
t=f.Get('hosts');n=t.GetEntries()
assert n==608094
t.SetEstimate(n+1);assert t.Draw("event_id:jet_pt","","goff")==n
v=t.GetV1();u=t.GetV2()
a=[(int(v[i]),int(u[i]>10),i)for i in range(n)]
skip={0}|set(map(int,Path('out/pool_2k_79516_ifgtykxi/drawn_blocks.txt').read_text().split()))
rng=random.Random(795160031)
pick=set(rng.sample([i for i in range(1,max(e//1000 for e,j,k in a)+1) if i not in skip],5000))
rows=[]
for j,bins in enumerate([[7,6,5,0],[7,6,5,0,1,4]]):
 for idx,(e,_,i) in enumerate(rng.sample([x for x in a if x[1]==j and x[0]//1000 in pick],875*len(bins))[:1750]):
  assert t.GetEntry(i)>0 and int(t.event_id)==e
  rows.append(dict(event=e,run=79516,block_hint=e//1000,trigger_mask=int(t.trigger_mask),jet_pt=float(t.jet_pt),eta=float(t.jet_eta),phi=float(t.jet_phi),jet_z=float(t.reco_zvtx),gt10=j,pc_plus=float(t.pc_plus_phi),pc_minus=float(t.pc_minus_phi),truth_bin=bins[idx//875]))
assert len(set(r['event']for r in rows))==3500
d=w/'out/highPt79516';d.mkdir()
with (d/'candidates.csv').open('x')as h:
 wr=csv.DictWriter(h,rows[0]);wr.writeheader();wr.writerows(rows)
