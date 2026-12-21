"""Freeze validated MB manifest identities for the independent paired control."""
from pathlib import Path as P
import csv,hashlib,json,sys,stat,os,datetime,tempfile
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
HERE=P(__file__).resolve().parent
ANALYSIS=HERE.parents[2]
BASE=P('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28')
OUT=ANALYSIS/'out/MC/run28_controls/MB_newtest_20261216'
OLD='6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e'
SOURCES=('MB','MB_newtest')
N=10000
CH=('mctruth','mc_track_match','jet_reco','pipi_reco','ppi_reco','pipi_likesign_reco','ppi_likesign_reco')
STREAMS={'g4':'G4Hits','calo':'DST_CALO_CLUSTER','truth':'DST_TRUTH_JET','mbd':'DST_MBD_EPD'}
def require(ok,message):
 if not ok:raise RuntimeError(str(message))
def digest(text):return hashlib.sha256(text).hexdigest()
def canonical(obj):return json.dumps(obj,sort_keys=True,separators=(',',':')).encode()
def marker(d,i):return d/'manifests'/f'{i:06d}.json'
def regular(f,size=None):
 s=f.lstat()
 require(stat.S_ISREG(s.st_mode) and s.st_size>0 and (size is None or s.st_size==size),f)
def valid(d,i,expected,frozen=None):
 p=marker(d,i)
 if p.exists():
  regular(p)
  m=json.loads(p.read_bytes())
  if frozen is not None:require(m==frozen,(i,'individual marker differs from frozen record'))
 else:
  require(not p.is_symlink() and frozen is not None,(i,'uncommitted segment'))
  m=frozen
 require((m['sample'],m['physical_sample'],m['run'],m['segment'],m['schema_version'],m['events'])==('MB','pythia8_Detroit',28,i,2,1000),(p,'wrong identity'))
 require(digest(canonical(m['code_sha256']))==m['code_digest']==expected,(p,'wrong production'))
 require(set(m['inputs'])==set(STREAMS),(p,'inputs'))
 for k,prefix in STREAMS.items():require(P(m['inputs'][k]).name==f'{prefix}_pythia8_Detroit-0000000028-{i:06d}.root',(p,k))
 files=m['files']; counts=m['output_entries']
 paths=[f'{ch}/outputKFParticle_{ch}_00000028_{i:05d}_00000.root' for ch in CH]
 require(set(files)<=set(paths) and counts['truth_jet']==1000 and 0<counts['jet_events']<=1000,p)
 require(all(type(counts[q])==int and counts[q]>=0 for q in ('truth_v0','hepmc_v0','decay_finder','TrackTruthMatches')+CH[3:]),p)
 for j,k in enumerate(paths):
  if k in files:regular(d/k,files[k])
  else:require(j>=3 and counts[CH[j]]==0 and not os.path.lexists(d/k), (p,'missing',k))
 return m
def dirs(d):
 for path in [d,*[d/k for k in CH]]:require(stat.S_ISDIR(path.lstat().st_mode),path)
def publish(path,raw):
 if path.exists():require(path.read_bytes()==raw,path);return
 with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:f.write(raw)
 try:os.link(f.name,path)
 finally:os.unlink(f.name)
def row(i,obj):
 e=obj['output_entries']
 return [str(i),digest(canonical(obj)),digest(canonical(obj['inputs'])),str(e['truth_v0']),str(e['TrackTruthMatches'])]
def old():
 d=BASE/'MB';dirs(d)
 OUT.mkdir(exist_ok=True,parents=True)
 src=d/'merge/final_20261215'
 expected=digest((src/'segments.jsonl').read_bytes())+'  segments.jsonl'
 require(expected in (src/'snapshot.sha256').read_text().splitlines(),src)
 require(digest((d/'merge/segments.jsonl').read_bytes())+'  segments.jsonl'==expected,'reference index')
 with (d/'merge/segments.jsonl').open() as fp:manifest=[json.loads(next(fp)) for _ in range(N)]
 def check(i):
  v=valid(d,i,OLD,manifest[i])
  require(v==manifest[i],(i,'differs from frozen merge'))
  return row(i,v)
 result=[]
 with ThreadPoolExecutor(max_workers=5) as workers:
  for j,item in enumerate(workers.map(check,range(N))):
   result.append('\t'.join(item))
   if j==0 or j%1000==999:print('old manifests',j+1,datetime.datetime.now(datetime.timezone.utc),flush=True)
 publish(OUT/'old.tsv',('\n'.join(result)+'\n').encode())
 print('Validated',N,'old segments',N*1000,'events',digest((OUT/'old.tsv').read_bytes()),flush=True)
if __name__=='__main__':old()
