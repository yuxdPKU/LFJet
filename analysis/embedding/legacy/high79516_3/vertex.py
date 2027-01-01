#!/usr/bin/env python3
from pathlib import Path as P
import sys,os,shutil,csv,json,re,tempfile,hashlib,statistics
from launch import launch
base=P(__file__).resolve().parent
w=base.parent; l=w.parents[2]
cases=P((base/'run_path.txt').read_text().strip())/'manifest.csv'
ref=w/'out/jet_cones_i8lzap6e'
def init():
    os.umask(0o077)
    groups={}
    for x in csv.DictReader(cases.open()):
        assert x["verified"]=='1'
        groups.setdefault(int(x["segment"]),[]).append(x)
    assert len(groups)==805 and sum(map(len,groups.values()))==875
    d=P((base/'run_path.txt').read_text().strip())
    assert not (d/'vertex').exists()
    (base/"run_path.txt").write_text(str(d));print(d,flush=True)
    if not (d/'common').exists():shutil.copytree(ref/'common',d/'common')
    src=(w/'replay_host_vertex.py').read_text()
    macro=l/'macro'
    sha=json.loads((d/'common/sync.json').read_text())['input']['sha']
    frozen=w/'out/jet_pv_79516_ukvyhpja'
    assert hashlib.sha256((frozen/'KFParticle_selections.C').read_bytes()).hexdigest()==sha['KFParticle_selections.C']
    code=(frozen/'Fun4All_LF_jet_seed.C').read_text()
    seed=json.loads((d/'common/sync.json').read_text())['input']['seed']
    start=(ref/'KS_JC/first.sh').read_text().split('cd "first"')[0]
    tasks=[]
    for seg,rows in sorted(groups.items()):
        key=f's{seg:05}';tasks.append(key);p=d/key;p.mkdir()
        (p/'hosts.json').write_text(json.dumps(sorted(rows,key=lambda x:int(x['raw_entry']))))
        seedpath=seed.replace("-00000.root",f"-{seg:05}.root")
        assert P(seedpath).is_file()
        (p/'Fun4All_LF_jet_seed.C').write_text(code)
        shutil.copy(frozen/'KFParticle_selections.C',p)
        n=max(int(x['seed_entry'])for x in rows)+1
        (p/'vertex.sh').write_text(start+f"""
set -e
export ROOT_INCLUDE_PATH="{d}/frozen/include:$ROOT_INCLUDE_PATH"
export LD_LIBRARY_PATH="{d}/frozen/lib:$LD_LIBRARY_PATH"
root.exe -l -b -q 'Fun4All_LF_jet_seed.C({n},"{seedpath}","./",false,true,0,false,"vertexQA.root")' >replay.log 2>&1
grep -q 'HOST_REPLAY status 0 events' replay.log
/usr/bin/python3 -B {base}/vertex.py check
touch vertex.ok
""")
    launch(d,'vertex',tasks)
def check():
    data=json.loads(P('hosts.json').read_text())
    vs=list(csv.DictReader(open("vertices.csv")))
    vk={v['event']:v for v in vs}
    assert len(vs)==len(vk)
    for r in data:
        v=vk[r["event"]]
        assert v['bc']=='0' and v['run']==r['run'] and abs(float(v['z'])-float(r['jet_z']))<1e-4 and int(v['ntracks'])>0,(r,v)
        r.update({k:v[k] for k in ('x','y','z','bc','ntracks')})
    P("targets.json").write_text(json.dumps(data))
if __name__=="__main__":
    if sys.argv[1]=='check':check()
    elif sys.argv[1]=='start':init()
