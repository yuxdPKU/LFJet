#!/usr/bin/env python3
"""Create a reproducible candidate pool for the 2k-host pilot. No job submission.
Run under the LFJet guard in ana.591. Raw positions and BC0 vertices still need replay."""
import os, csv, statistics, math, json, hashlib, random, tempfile, collections
from pathlib import Path
import ROOT as R
R.gROOT.SetBatch(True)
os.umask(0o077)
work=Path(__file__).resolve().parents[1]
folder=work/'out/jet_hosts_ana591_5h7fb8hj'
sync=work/'out/jet_sync_79516_0nfmwuy_'
src=folder/'hosts_79516.root'
run=79516
seed=795160022
rng=random.Random(seed)
d=Path(tempfile.mkdtemp(prefix='pool_2k_79516_',dir=work/'out'))
print('Pool', d,flush=True)
file=R.TFile.Open(str(src))
assert file and not file.IsZombie()
tree=file.Get('hosts')
assert tree.GetEntries()==608094
tree.SetEstimate(tree.GetEntries()+1)
n=tree.Draw('event_id:jet_pt','', 'goff')
assert n==tree.GetEntries()
event=tree.GetV1(); pt=tree.GetV2()
# The event-number block is a planning hint only. Route to the actual DST by header.
nblocks=1+max(int(event[i])//1000 for i in range(n))
blocks=set(rng.sample(range(1,nblocks),1000))
pools=[[],[]]
for i in range(n):
    if int(event[i])//1000 in blocks:
        pools[int(pt[i]>10)].append(i)
assert min(map(len,pools))>=1000
selected=sorted(sum((rng.sample(group,1000) for group in pools),[]))
assert len(set(selected))==2000
excluded=set(int(r['event']) for r in csv.DictReader((sync/'hosts_79516_00000.csv').open()))
counts=collections.Counter()
out=[]
for i in selected:
    assert tree.GetEntry(i)>0
    e=int(tree.event_id)
    assert e not in excluded and tree.run_id==run and tree.trigger_mask
    assert math.isfinite(tree.reco_zvtx) and abs(tree.reco_zvtx)<10 and tree.jet_pt>5 and abs(tree.jet_eta)<=.7
    counts[e//1000]+=1
    out.append(dict(run=run,event=e,block_hint=e//1000,host_row=i,source_entry=int(tree.source_entry),jet_pt=float(tree.jet_pt),
        gt10=int(tree.gt10),eta=float(tree.jet_eta),phi=float(tree.jet_phi),pc_plus=float(tree.pc_plus_phi),pc_minus=float(tree.pc_minus_phi),
        jet_z=float(tree.reco_zvtx),trigger_mask=int(tree.trigger_mask),bit12=int(tree.gl1_bit12)))
file.Close()
assert len({r['event']for r in out})==2000 and sum(r['gt10']for r in out)==1000
with (d/'candidates.csv').open('w') as f:
    writer=csv.DictWriter(f,list(out[0]));writer.writeheader();writer.writerows(out)
cfg=json.loads((sync/'sync.json').read_text())
data={}
for kind,path in [('seed',cfg['input']['seed']),('raw',cfg['combined'])]:
    files=[Path(path.replace('-00000.root',f'-{i:05d}.root')) for i in sorted(counts)]
    sizes=[f.stat().st_size if f.is_file() else 0 for f in files]
    data[kind]=dict(missing=sum(s==0 for s in sizes),bytes=sum(sizes))
summary=dict(source=str(src),seed=seed,source_sha=hashlib.sha256(src.read_bytes()).hexdigest(),run=run,
    status='planning only; exact event keys, trigger, BC0 xyz and input locations must be verified',
    excluded_block=0,drawn_blocks=len(blocks),candidate_counts=list(map(len,pools)),selected=[1000,1000],
    blocks_used=len(counts),per_block=dict(sorted(collections.Counter(counts.values()).items())),
    inputs=data,no_bit12=sum(1-r['bit12']for r in out),new_probes=len(out)*9,
    host_target_low=560661,host_target_high=47433)
(d/'drawn_blocks.txt').write_text('\n'.join(map(str,sorted(blocks)))+'\n')
(d/'planning.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary))
