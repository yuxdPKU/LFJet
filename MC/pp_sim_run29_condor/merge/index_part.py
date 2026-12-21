#!/usr/bin/env python3
"""Validate and checkpoint a bounded block of existing Run 29 commit records."""
import hashlib, json, os, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
ctrl=Path('/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor')
sys.path.insert(0,str(ctrl))
import run_segment as runner
s=sys.argv[1]
start=int(sys.argv[2])
if s not in runner.PHYSICAL_SAMPLES or start<0 or start%250 or start>=10000:raise ValueError((s,start))
base=Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')/s
path=ctrl/'index_cache'/s/f'{start:06d}.jsonl'
def require(ok,message):
 if not ok:raise RuntimeError(str(message))
def sha(x):return hashlib.sha256(x).hexdigest()
def check():
 table=ctrl/'inputs'/f'{s}_{start//5000*5000:06d}.tsv'
 src=table.read_bytes()
 require(sha(src)==json.loads((ctrl/'lists.sha256.json').read_text())[table.name],table)
 records=src.decode().splitlines()
 production=json.loads((ctrl/'code.json').read_text())
 require(len(records)==5000,table)
 batch=[]
 for seg in range(start,start+250):
  f=base/'manifests'/f'{seg:06d}.json'
  with os.fdopen(os.open(f,os.O_RDONLY|os.O_NOFOLLOW),'rb')as fp:
   marker=json.load(fp)
  row=records[seg%5000].split()
  require(marker['sample']==s and marker['physical_sample']==runner.PHYSICAL_SAMPLES[s] and
    marker['run']==29 and marker['schema_version']==2 and marker['events']==marker['output_entries']['truth_jet']==1000 and
    marker['code_digest']==production['code_digest'] and marker['code_sha256']==production['code_sha256'] and
    marker['segment']==seg==int(row[0]) and marker['inputs']==dict(zip(runner.STREAMS,row[1:])),f)
  channels={str(runner.output_file(Path(),ch,seg)):ch for ch in runner.CHANNELS}
  require(set(marker['files'])<=set(channels),f)
  for name,ch in channels.items():
   if name in marker['files']:require(marker['files'][name]>0,name)
   else:require(ch in runner.KFP_CHANNELS and marker['output_entries'][ch]==0,name)
  batch.append(json.dumps(marker,sort_keys=True,separators=(',',':'))+'\n')
 return ''.join(batch).encode()
data=check()
if path.exists():require(path.read_bytes()==data,path)
else:
 with tempfile.NamedTemporaryFile(dir=path.parent,delete=False)as fp:
  fp.write(data);fp.flush();os.fsync(fp.fileno())
 try:os.link(fp.name,path)
 finally:os.unlink(fp.name)
print('Verified',s,start,start+249,sha(data),flush=True)

