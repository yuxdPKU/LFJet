"""Prepare an input manifest for the approved Run 79516 extension. No job submission."""
from pathlib import Path
import csv,json,collections,random,tempfile,os
os.umask(0o077)
base=Path(__file__).resolve().parent
pool=base.parent/'out/pool_2k_79516_ifgtykxi'
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
ids=read(pool/'keys_b2bjimmn/inputs.csv')
eligible=read(pool/'candidates.csv')
assert len(ids)==len(eligible)==2000
lookup={e['event']:e for e in ids}
assert len(lookup)==len(set(t['event'] for t in eligible))==2000
segments=collections.defaultdict(list)
for e in eligible:
    rec=lookup[e['event']]
    assert e['run']=='79516' and rec['verified']=='1' and int(rec['bco'])>0
    assert int(rec['scaled_gl1']) & sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
    assert float(e['jet_pt'])>5 and abs(float(e['eta']))<=.7 and abs(float(e['jet_z']))<10
    assert (float(e['jet_pt'])>10)==bool(int(e['gt10']))
    e.update(rec)
    segments[int(e['segment'])].append(e)
assert len(segments)==869
seed=795160025
rng=random.Random(seed)
edges=[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]
for flag in (0,1):
    rows=[e for e in eligible if int(e['gt10'])==flag]
    bins=list(range(8))*125
    assert len(rows)==len(bins)
    rng.shuffle(bins)
    for e,i in zip(rows,bins):e.update(truth_bin=i,pt_low=edges[i],pt_high=edges[i+1])
# Keep all events of a raw segment in a single simulation file per species and orientation.
batches=[[] for i in range(40)]
for seg in sorted(segments,key=lambda s:(-len(segments[s]),s)):
    group=min(batches,key=len)
    group.extend(sorted(segments[seg],key=lambda x:int(x['raw_entry'])))
assert {len(g) for g in batches}=={50}
manifest=[]
for index,group in enumerate(batches):
    for slot,e in enumerate(group):
        manifest.append(dict(batch=index,slot=slot,**e))
summary=collections.Counter((e['gt10'],e['truth_bin'])for e in manifest)
assert len(summary)==16 and set(summary.values())=={125}
assert len(set((e['batch'],e['segment'])for e in manifest))==869
folder=Path(tempfile.mkdtemp(prefix='plan2k_',dir=pool))
with (folder/'hosts.csv').open('x')as f:
    wr=csv.DictWriter(f,manifest[0]);wr.writeheader();wr.writerows(manifest)
s=dict(status='Input plan only. Check BC0 xyz before generation. No simulation or submission.',bins=edges,bin_shuffle_seed=seed,hosts=len(manifest),segments=len(segments),batches=len(batches),batch_size=50,hosts_per_stratum_per_bin=125,preverified_pilot_overlap=len({e['event']for e in manifest}&{j['event']for j in read(pool/'io20_d9e8zoxf/cases.csv')}),entry0=sum(int(x['raw_entry'])==0 for x in manifest))
(folder/'plan.json').write_text(json.dumps(s,indent=2))
print(folder,s)