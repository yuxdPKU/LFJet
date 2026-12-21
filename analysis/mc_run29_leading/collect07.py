"""Bounded orchestration. All ROOT file reads and histogram filling are C++."""
from pathlib import Path as P
import hashlib,datetime,sys,subprocess as sp,tempfile,os,concurrent.futures as cf
D=P(__file__).resolve().parent
O=D.parent/'out/MC/run29_leading/eta07'
R=P('/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/nopileup/jets/run0029')
samples={'MB':'Detroit','Jet10GeV':'Jet10','Jet12GeV':'Jet12','Jet20GeV':'Jet20'}
B=O/'blocks'
def sha(x):return hashlib.sha256(x).hexdigest()
def files(s,start):
 g=samples[s]
 return ''.join(f'{s}\t{i}\t{R/g.lower()}/DST_TRUTH_JET_pythia8_{g}-0000000029-{i:06d}.root\n' for i in range(start,start+50))
def check(raw,s,start):
 lines=raw.decode().splitlines()
 assert len(lines)==50
 for i,row in enumerate(lines,start):
  name,k,nev,lumi,xsec,missing,peak,*vals=row.split()
  assert name==s and int(k)==i and int(nev)==1000 and abs(float(lumi)*float(xsec)-1000)<.0001
  assert 0<=int(missing)<=1000 and 0<=float(peak)<200
  h={int(p.split(':')[0]):int(p.split(':')[1])for p in vals}
  assert min(h)>=0 and max(h)<2000 and sum(h.values())==1000 and min(h.values())>0 and len(h)==len(vals)
  assert int(missing)<=h.get(0,0)
def block(a):
 s,i=a
 prefix=f'{s}_{i:06d}_'
 found=list(B.glob(prefix+'*.tsv'))
 if found:
  assert len(found)==1
  raw=found[0].read_bytes();assert sha(raw)==found[0].stem[len(prefix):]
  check(raw,s,i);return
 with tempfile.TemporaryDirectory(dir=O,prefix='.read-')as t:
  root=P(t);inp=root/'input';out=root/'data'
  inp.write_text(files(s,i))
  sp.run([str(O/'scan'),str(inp),str(out)],check=True)
  raw=out.read_bytes();check(raw,s,i)
  os.link(out,B/(prefix+sha(raw)+'.tsv'))
def stage(first,stop):
 plan=[(s,i)for i in range(first,stop,50)for s in samples]
 with cf.ThreadPoolExecutor(max_workers=4) as pool:
  for n,_ in enumerate(pool.map(block,plan),1):
   if n%10==0 or n==1:print(datetime.datetime.now(datetime.timezone.utc),first,'blocks',n,'/',len(plan),flush=True)
if __name__=='__main__':
 B.mkdir(exist_ok=True)
 for lo,hi in [(0,5000),(5000,10000)]:
  stage(lo,hi)
  print('READY',hi,flush=True)
