#!/usr/bin/env python3
"""Freeze common single-interaction Run 29 segments. Do not silently renumber gaps."""
import os, sys, hashlib, json, time, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
from submit_run29 import PROJECT, LISTS, PRODUCTION, write_items, CONTROL
from run_segment import PHYSICAL_SAMPLES,STREAMS
assert tuple(LISTS)==tuple(STREAMS)
def put(f,payload):
 if f.exists():
  if f.is_symlink() or f.read_bytes()!=payload:raise ValueError('changed inputs: '+str(f))
  return
 f.parent.mkdir(parents=True,exist_ok=True)
 with tempfile.NamedTemporaryFile(dir=f.parent,delete=False)as temp:temp.write(payload)
 try:
  os.chmod(temp.name,0o444);os.link(temp.name,f)
 finally:Path(temp.name).unlink()
def create():
 catalog={}
 for name,phys in PHYSICAL_SAMPLES.items():
  folder=PROJECT/'list_run29'/name
  for stream,(fn,rel) in LISTS.items():
   path=PRODUCTION/rel/'run0029'/phys.removeprefix('pythia8_').lower()
   existing=set(os.listdir(path))
   files=[f'{STREAMS[stream]}_{phys}-0000000029-{i:06d}.root' for i in range(10000)]
   missing=set(files)-existing
   if missing:raise FileNotFoundError(str(path)+': '+str(sorted(missing)[:4]))
   raw=''.join(str(path/f)+'\n'for f in files).encode()
   put(folder/fn,raw)
   catalog[name+'/'+fn]=hashlib.sha256(raw).hexdigest()
  for start in (0,5000):
   with tempfile.TemporaryDirectory()as tmp:
    items=Path(tmp)/'args.tsv'
    write_items(name,range(start,start+5000),items)
    raw=items.read_bytes()
    assert len(raw.splitlines())==5000 and all(len(l.split())==7 and int(l.split()[0])==start+j for j,l in enumerate(raw.splitlines()))
    target=f'{name}_{start:06d}.tsv'
    put(CONTROL/'inputs'/target,raw)
    catalog[target]=hashlib.sha256(raw).hexdigest()
  print(name,'10000 segments x 6 inputs',flush=True)
 put(CONTROL/'lists.sha256.json',(json.dumps(catalog,sort_keys=True,indent=2)+'\n').encode())
if __name__=='__main__':create()

