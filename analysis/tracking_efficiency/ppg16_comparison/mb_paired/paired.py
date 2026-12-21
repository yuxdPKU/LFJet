"""Append-only raw scan cache and checked paired summaries. Does not submit jobs."""
import argparse,subprocess as sp,shutil,time,re,configparser
from inventory_mb import *
from contextlib import contextmanager
NEW='85520e1e6ab91838d58fcf1fcd46785eefdd5972c65769ebf536fe9e6251c7c0'
OLDTSV='9595a67f02f4962441b23be826743830dc0f0786f62d3a07ab41ff311d6cc8b0'
@contextmanager
def exclusive():
 gate=OUT/'.paired_active'
 gate.mkdir()
 try:yield
 finally:gate.rmdir()
def run(*args,cwd=OUT):
 sp.run([str(x)for x in args],cwd=cwd,check=True)
def verify_base():
 run('sha256sum','--quiet','-c','old.sha256')
 require(digest((OUT/'old.tsv').read_bytes())==OLDTSV,'baseline manifest changed')
 manifest=(OUT/'old.tsv').read_text().splitlines()
 old=(OUT/'old_records.tsv').read_text().splitlines()
 require(len(manifest)==len(old)==N,'incomplete baseline')
 idx=BASE/'MB/merge/segments.jsonl'
 regular(idx)
 with idx.open() as fp:
  for i in range(N):
   meta=json.loads(next(fp))
   require('\t'.join(row(i,meta))==manifest[i],('old control changed',i))
   require(old[i].split('\t')[:3]==manifest[i].split('\t')[:3],('stale baseline',i))
 return [line.split('\t') for line in old]
def lines(p):return [l.split('\t')for l in p.read_text().splitlines()]
def records(new):
 d=new/'manifests'
 inventory={}
 idx=new/'merge/segments.jsonl'
 if os.path.lexists(idx):
  regular(idx)
  with idx.open()as fp:
   for i,line in enumerate(fp):
    m=json.loads(line)
    require(m['segment']==i and 0<=i<N,(i,'ordered full index required'))
    inventory[i]=m
  require(len(inventory)==N,'partial index')
 if os.path.lexists(d):
  require(stat.S_ISDIR(d.lstat().st_mode),d)
  for p in d.iterdir():
   if re.fullmatch('[0-9]{6}[.]json',p.name):
    i=int(p.stem);require(i<N,(i,'unexpected new marker'))
    inventory.setdefault(i,None)
 return inventory
def validate_pair(a,b):
 require(a[0]==b[0] and a[2:6]==b[2:6],('truth IDs, event exposure or input SHA differ',a[0]))
 require(len(a[7])==len(b[7])and all(a[7][i:i+5]==b[7][i:i+5]for i in range(0,len(a[7]),7)),('different truth flags',a[0]))
def collect(cache):
 done={}
 for file in sorted(cache.glob('block_*.tsv')):
  regular(file)
  require(digest(file.read_bytes())==file.stem[6:],file)
  for x in lines(file):
   i=int(x[0]);require(i not in done and i<N and i>=0 and len(x)==8,('conflicting cached segment',i))
   done[i]=x
 return done
def content(rows):return (''.join('\t'.join(x)+'\n' for x in rows)).encode()
def summarize(selected,old,scope):
 ids=sorted(selected)
 require(ids and (scope!='full' or ids==list(range(N))),'full requires exactly 10,000 validated paired segments')
 data=content(selected[i] for i in ids)
 identity=digest(data)
 parent=OUT/'snapshots';parent.mkdir(exist_ok=True)
 dest=parent/('full_10000' if scope=='full' else f'partial_{len(ids):05}_{identity[:12]}')
 if dest.exists():
  run('sha256sum','--quiet','-c','checked.sha256',cwd=dest);require(digest((dest/'selected.tsv').read_bytes())==identity,dest)
  print('Reused',dest,flush=True);return
 with tempfile.TemporaryDirectory(dir=parent,prefix='.draft-')as tmp:
  t=P(tmp)
  (t/'selected.tsv').write_bytes(data)
  (t/'segment_list.txt').write_text(''.join(f'{i:06d}\n'for i in ids))
  run(OUT/'reduce',scope,OUT,t)
  table=HERE.parent/'table3.csv'
  require(digest(table.read_bytes())=='9ace12051816e20b127e85e5515874cd47ac44c9082151cab9a9379d4d47d341','Table 3 reference has changed')
  run(OUT/'plot_mb',t/'counts.csv',table,len(ids),cwd=t)
  (t/'manifest.json').write_text(json.dumps(dict(n_segments=len(ids),scope=scope,MB=OLD,MB_newtest=NEW,selected_sha256=identity,old_tsv_sha256=OLDTSV,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n')
  (t/'checked.sha256').write_text(''.join(digest(p.read_bytes())+'  '+p.name+'\n'for p in sorted(t.glob('*'))))
  run('sha256sum','--quiet','-c','checked.sha256',cwd=t)
  os.rename(t,dest)
 print('Published',dest,flush=True)
def read_chunk(ids,manifest,new,old,folder):
 with tempfile.TemporaryDirectory(dir=OUT,prefix='.scan-') as tmp:
  p=P(tmp)
  (p/'list').write_bytes(content(manifest[i]for i in ids))
  run(OUT/'scan_paired','flat',new,p/'list',p/'new')
  res=lines(p/'new');require([int(r[0])for r in res]==ids,'unexpected block')
  for i,r in zip(ids,res):
   require(r[:3]==manifest[i][:3]and r[5:7]==manifest[i][3:],('input row',i))
   validate_pair(old[i],r)
  raw=(p/'new').read_bytes()
  if folder:publish(folder/('block_'+digest(raw)+'.tsv'),raw)
  return res
def main():
 p=argparse.ArgumentParser()
 p.add_argument('mode',choices=['partial','full','cache','selftest','baseline','status'])
 p.add_argument('--chunk',type=int,default=50)
 p.add_argument('--jobs',type=int,default=2)
 p.add_argument('--limit',type=int,default=N)
 args=p.parse_args()
 require(1<=args.jobs<=4 and 1<=args.chunk<=250 and 1<=args.limit<=N,'invalid job/count/limit')
 with exclusive():
  old=verify_base()
  if args.mode=='baseline':
   path=OUT/'baseline_10000'
   if not path.exists():path.mkdir();run(OUT/'reduce','baseline',OUT,path)
   print('Verified original baseline',path);return
  if args.mode=='selftest':
   ids=[0,1,49,189,3333,8499,9999]
   control=read_chunk(ids,[l.split('\t')for l in (OUT/'old.tsv').read_text().splitlines()],BASE/'MB',old,None)
   require(all(x==old[i]for i,x in zip(ids,control)),'old flat and merged blocks differ')
   with tempfile.TemporaryDirectory(dir=OUT,prefix='.test-')as tmp:
    t=P(tmp);(t/'selected.tsv').write_bytes(content(control))
    run(OUT/'reduce','partial',OUT,t)
    with (t/'paired.csv').open()as f:
     for r in csv.DictReader(f):require(r['old_only']==r['new_only']=='0' and r['old_M']==r['new_M'],'old versus old differs')
    print('PASS flat vs merged old, seven nonconsecutive segments, no production result emitted')
   return
  new=BASE/'MB_newtest';inventory=records(new)
  cache=OUT/'new_blocks';cache.mkdir(exist_ok=True)
  done=collect(cache);ids=sorted(inventory)
  print('Available',len(ids),'validated cache',len(done),'mode',args.mode,flush=True)
  if args.mode=='status':return
  if args.mode=='full':require(ids==list(range(N))and args.limit==N,'incomplete new exposure')
  if not ids:print('No completed segments yet');return
  dirs(new)
  def validate(i):
   result=row(i,valid(new,i,NEW,inventory[i]))
   require(result[2]==old[i][2],('different original inputs',i))
   return (i,result)
  with ThreadPoolExecutor(max_workers=5) as w:manifest=dict(w.map(validate,ids))
  for i,r in done.items():
   require(i in manifest and r[:3]==manifest[i][:3],('cached segment no longer valid',i));validate_pair(old[i],r)
  missing=[i for i in ids if i not in done][:args.limit]
  blocks=[missing[i:i+args.chunk] for i in range(0,len(missing),args.chunk)]
  def read(chunk):return read_chunk(chunk,manifest,new,old,cache)
  with ThreadPoolExecutor(max_workers=args.jobs)as pool:
   for block in pool.map(read,blocks):
    done.update((int(v[0]),v)for v in block)
    print('Paired',len(done),'of',len(ids),flush=True)
  if args.mode=='cache' or not done:return
  if len(done)==N and args.mode!='full':
   print('All segments present. Use full to verify and publish.');return
  summarize(done,old,args.mode)
if __name__=='__main__':main()
