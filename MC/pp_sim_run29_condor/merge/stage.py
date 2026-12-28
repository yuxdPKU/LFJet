from pathlib import Path as P
import hashlib,json,sys,time,subprocess
w=P(__file__).resolve().parent
c=w.parent
sample,phase=sys.argv[1:]
d=P('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')/sample
folder=d/'merge/full_40000'
code=json.loads((c/'code.json').read_text())['code_digest']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,b):
 if p.is_file():assert p.read_bytes()==b;return
 tmp=p.with_suffix(p.suffix+'.partial.'+str(time.time_ns()))
 tmp.write_bytes(b)
 tmp.rename(p)
idx=folder/'segments.jsonl'
if phase=='index':
 chunks=[c/'index_cache'/sample/f'{i:06d}.jsonl'for i in range(0,10000,250)]
 deadline=time.monotonic()+28000
 while not all(p.is_file() for p in chunks):
  if time.monotonic()>deadline:raise RuntimeError("Missing index chunks")
  time.sleep(40)
 write(idx,b''.join(p.read_bytes()for p in chunks))
 subprocess.run([str(w/'run29_merge'),str(d),'--index','full_40000'],check=True)
 ls=folder/'segment_list.txt'
 write(ls,''.join(f'{i:06d}\n'for i in range(10000)).encode())
 write(folder/'snapshot.sha256',f'{sha(idx)}  segments.jsonl\n{sha(ls)}  segment_list.txt\n'.encode())
elif phase=='verify':
 import ROOT
 paths={}
 for ch in (w/'channels.txt').read_text().split():
  p=folder/f'all_{ch}_29.root'
  f=ROOT.TFile.Open(str(p))
  assert f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered) and f.Get('LFJetCode').GetTitle()==code and f.Get('LFJetSample').GetTitle()==sample
  if ch in ('mctruth','vertex_qa'):assert f.Get('truth_jet' if ch=='mctruth' else 'VertexQA').GetEntries()==10000000
  f.Close();paths[p.name]=[p.stat().st_size,p.stat().st_mtime_ns]
 write(folder/'verified.json',json.dumps(dict(sample=sample,tag='full_40000',sha256=sha(idx),code=code,root=paths),sort_keys=True).encode())
else:raise ValueError(phase)
print('validated',sample,phase,flush=True)
