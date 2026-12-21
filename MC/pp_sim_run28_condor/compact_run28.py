from pathlib import Path
import json, hashlib, time, os, re, stat, fcntl, sys, datetime
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
base=Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28')
samples={'Jet5GeV':10000,'Jet8GeV':10000,'Jet12GeV':10000,'Jet20GeV':10000,'MB':20000}
prod="6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e"
def check(v,x):
 if not v:raise ValueError(str(x))
def fmt(row):return (json.dumps(row,indent=2,sort_keys=True)+'\n').encode()
def index(s,n):
 folder=base/s
 file=folder/'merge/segments.jsonl'
 sha=hashlib.sha256(file.read_bytes()).hexdigest()
 frozen=folder/'merge/final_20261215'
 check(not file.is_symlink() and file.samefile(frozen/'segments.jsonl') and sha+'  segments.jsonl' in (frozen/'snapshot.sha256').read_text(),file)
 records=file.read_bytes().splitlines()
 check(len(records)==n and not folder.is_symlink(),folder)
 return file,records,sha
def run(s,n,action):
 root=base/s
 path=root/'manifests'
 with (root/'.publish.lock').open('rb') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  idx,lines,sha=index(s,n)
  names={f'{i:06d}.json' for i in range(n)}
  if action=='restore':
   path.mkdir(exist_ok=True)
  actual=set(os.listdir(path)) if path.is_dir() else set()
  check(not path.is_symlink() and actual<=names and (action!='audit' or actual==names),path)
  def one(i):
   f=path/f'{i:06d}.json'
   m=json.loads(lines[i])
   check((m['segment'],m['sample'],m['events'],m['code_digest'],m['run'],m['schema_version'])==(i,s,1000,prod,28,2),f)
   if f.name not in actual:
    if action=='restore':
     with f.open('xb') as g:g.write(fmt(m))
    else:return Counter()
   st=f.lstat()
   check(stat.S_ISREG(st.st_mode) and st.st_nlink==1,f)
   blob=f.read_bytes()
   check(json.loads(blob)==m,f)
   return Counter(files=1,logical=st.st_size,allocated=512*st.st_blocks,byte_exact=int(blob==fmt(m)))
  with ThreadPoolExecutor(10) as ex:
   t=Counter()
   for result in ex.map(one,range(n)):t.update(result)
  print(s,action,dict(t),'index',idx.stat().st_size,sha,flush=True)
  if action=='compact':
   check(t['byte_exact']==len(actual) and index(s,n)[2]==sha, 'inexact '+s)
   if not path.exists():return
   check(set(os.listdir(path))==actual,path)
   def discard(i):
    f=path/f'{i:06d}.json'
    if f.name not in actual:return 0
    check(not f.is_symlink() and f.read_bytes()==fmt(json.loads(lines[i])),f)
    f.unlink()
    return 1
   with ThreadPoolExecutor(8) as ex:
    check(sum(ex.map(discard,range(n)))==len(actual),path)
   path.rmdir()
   check(not path.exists() and index(s,n)[2]==sha,idx)
   print('consolidated',s,'without change to',str(idx),flush=True)
def main(action):
 check(action in ('audit','compact','restore'),'invalid action')
 for s,n in samples.items():run(s,n,action)
 print('DONE',action,datetime.datetime.now(datetime.timezone.utc).isoformat(),flush=True)
if __name__=="__main__":main(sys.argv[1] if len(sys.argv)==2 else 'audit')
