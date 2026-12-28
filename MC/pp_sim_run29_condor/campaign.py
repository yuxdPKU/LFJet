#!/usr/bin/env python3
"""One local Run 29 schedd. Commands may be repeated without republishing a wave."""
import sys,os,json,subprocess,hashlib,socket,tempfile,re,time
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone
sys.dont_write_bytecode=True
from submit_run29 import check_preview,CONTROL as C,PROJECT as P
import run_segment as runner
BASE=Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')
ROSTER={node:(sample,int(first)) for node,sample,first,last in
        (line.split() for line in (C/'nodes.tsv').read_text().splitlines())}
PLAN={node:pair[0] for node,pair in ROSTER.items()}
host=socket.gethostname().split('.')[0]
s,FIRST=ROSTER[host]
out=BASE/s
job=C/'run29.job'
D=json.loads((C/'code.json').read_text())
code=D['code_digest']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def need(v,msg):
 if not v:raise RuntimeError(str(msg))
def write(f,o,exclusive=False):
 text=json.dumps(o,indent=2,sort_keys=True)+'\n'
 with f.open('x' if exclusive else 'w')as fp:
  fp.write(text);fp.flush();os.fsync(fp.fileno())
def cmd(argv,t=180):
 z=subprocess.run([sys.executable,str(C/'run_guarded.py'),'--timeout',str(t),'--',*map(str,argv)],cwd=P,capture_output=True,text=True)
 need(z.returncode==0,(argv,z.returncode,z.stderr[-900:],z.stdout[-500:]))
 return z.stdout
def active():
 if s=='Jet20GeV' and (C/'receipts/jet20_routing/proposed.json').exists():
  from jet20_routing import menu
  return {i:(int(cl),proc,state)for i,(site,cl,proc,state,starts) in menu().items()}
 text=cmd(['condor_q','xyu3','-constraint',f'LFJetCampaign=="LFJet-pp-run29-ppg16v1" && LFJetSample=="{s}"','-af','ClusterId','ProcId','JobStatus','LFJetSample','LFJetSegment','LFJetCode'],55)
 a={}
 for row in text.splitlines():
  cl,proc,state,name,i,digest=row.split()
  need(name==s and digest==code and int(i) not in a,row)
  a[int(i)]=(int(cl),int(proc),int(state))
 return a
def files():
 # Sealed samples use the same sorted index as the production and C++ readers.
 index=out/'merge'/'segments.jsonl'
 if index.exists():
  need(index.is_file() and not index.is_symlink(),index)
  marker=json.loads((out/'merge/full_40000/verified.json').read_bytes())
  need(marker['sample']==s and marker['code']==code and marker['tag']=='full_40000' and marker['sha256']==sha(index),index)
  seen=set()
  with index.open('rb')as stream:
   for i,raw in enumerate(stream):
    obj=json.loads(raw)
    need(obj['segment']==i and obj['sample']==s and obj['run']==29 and obj['events']==1000 and obj['code_digest']==code,(index,i))
    seen.add(i)
  need(len(seen)==10000,index)
  return seen
 if not (out/'manifests').exists():return set()
 return {int(n[:6]) for n in os.listdir(out/'manifests') if re.fullmatch('[0-9]{6}[.]json',n)}
def inputs(start):
 key=f'{s}_{start:06d}.tsv';table=C/'inputs'/key
 need(sha(table)==json.loads((C/'lists.sha256.json').read_text())[key],key)
 return table
def completion_evidence(start):
 # Worker commits its marker last, after ROOT reopen, count, staged hash and atomic links.
 # Cross-check every single proc independently using the matching schedd receipt.
 prefix=f'LFJet29-{s}-{start}-{start+4999}'
 receipt=C/'receipts'/prefix
 record=json.loads((receipt/'submitted.json').read_text())
 need(record['code']==code and record['sha256']==sha(inputs(start)) and record['host']==host and record['label']==prefix,record)
 cl=record['reply'].split('.')[0]
 need(cl.isdecimal(),cl)
 fields=['ClusterId','ProcId','LFJetSegment','JobStatus','ExitBySignal','ExitCode','LFJetCode','LFJetSample']
 lines=cmd(['condor_history',cl,'-constraint','Owner=="xyu3" && LFJetCampaign=="LFJet-pp-run29-ppg16v1"','-limit','5000','-af',*fields],120)
 ok=set()
 for line in lines.splitlines():
  cluster,j,i,stat,signal,exitcode,build,sample=line.split()
  need((cluster,int(i),build,sample)==(cl,int(j)+start,code,s),line)
  if stat=='4' and signal.lower()=='false' and exitcode=='0':ok.add(int(i))
 # The schedd history may expire before the last process exits. Use the
 # original per-cluster event log together with the immutable submit receipt
 # and all 5000 committed outputs. Never accept an ambiguous or abnormal exit.
 if len(ok)<5000:
  import stat
  log=Path('/tmp')/f'lfjet-xyu3-run29-{host}-{cl}.log'
  if log.exists():
   info=log.lstat()
   if stat.S_ISREG(info.st_mode) and info.st_uid==os.getuid() and info.st_size<200000000 and info.st_mtime>=record['submitted']-10:
    with os.fdopen(os.open(log,os.O_RDONLY|os.O_NOFOLLOW),'r',errors='replace')as fp:events=fp.read()
    jobs=re.findall(r'^005 \(0*'+re.escape(cl)+r'\.(\d+)\.0+\)[^\n]*\n([^\n]+)',events,re.M)
    commits={int(j)+start for j,t in jobs if t.strip()=='(1) Normal termination (return value 0)'}
    if len(jobs)==5000 and commits==set(range(start,start+5000)):
     print('Validated complete successful exit log',log,len(commits),flush=True)
     ok.update(commits)
 missing=set(range(start,start+5000))-ok
 if missing:
  print('Nonstandard history, verify these directly',len(missing),sorted(missing)[:15],flush=True)
  validated(start,missing)
 check=dict(host=host,sample=s,verified_worker_exits=len(ok),supplement=len(missing),time=time.time(),cluster=cl,source=code)
 write(receipt/'first_pass_complete.json',check)
 print('All 5000 publication markers accounted for',check,flush=True)
def validated(start,subset=None):
 tab=inputs(start)
 for i,line in enumerate(tab.read_text().splitlines(),start):
  if subset is not None and i not in subset:continue
  fields=line.split()
  path=out/'manifests'/f'{i:06d}.json'
  need(path.is_file() and not path.is_symlink(),path)
  r=json.loads(path.read_bytes())
  need(r['sample']==s and r['physical_sample']==runner.PHYSICAL_SAMPLES[s] and r['run']==29 and r['events']==1000 and r['output_entries']['truth_jet']==1000 and r['segment']==i==int(fields[0]) and r['code_digest']==code and r['code_sha256']==D['code_sha256'] and r['inputs']==dict(zip(runner.STREAMS,fields[1:])),path)
  names={str(runner.output_file(Path(),ch,i)):ch for ch in runner.CHANNELS}
  need(set(r['files'])<=set(names),path)
  for fn,ch in names.items():
   if fn in r['files']:
    f=out/fn
    need(not f.is_symlink() and f.stat().st_size==r['files'][fn]>0,f)
   else:need(ch in runner.KFP_CHANNELS and r['output_entries'][ch]==0 and not os.path.lexists(out/fn),path)
def commit(start,dry=False):
 need(s!='Jet20GeV' or not (C/'receipts/jet20_routing/proposed.json').exists(),'use split Jet20 dispatch only')
 need(start==FIRST and start in (0,5000),('wrong segment range for node',host,start))
 inventory=json.loads((C/'lists.sha256.json').read_text())
 from submit_run29 import LISTS
 for fn,_ in LISTS.values():
  f=P/'list_run29'/s/fn
  need(f.is_file() and inventory.get(s+'/'+fn)==sha(f),f'Prepare current input lists first: {f}')
 tab=inputs(start)
 need(sha(job)==D['job'] and sha(C/'run_segment.py')==D['worker'] and runner.live_code_digest(C/'macro')==code,'production changed')
 ids=range(start,start+5000)
 label=f'LFJet29-{s}-{start}-{start+4999}'
 receipt=C/'receipts'/label
 receipt.mkdir(exist_ok=True,parents=True)
 if (receipt/'submitted.json').is_file():
  print('Already submitted',label,(receipt/'submitted.json').read_text()[:100]);return
 need(not (receipt/'request.json').exists(),'Unconfirmed request. Check history before any retry.')
 current=active();done=files()
 need(not set(ids).intersection(done|set(current)),'range already started')
 need(not cmd(['condor_history','-constraint',f'Owner=="xyu3" && LFJetCampaign=="LFJet-pp-run29-ppg16v1" && LFJetSample=="{s}" && LFJetCode=="{code}" && LFJetSegment>={start} && LFJetSegment<{start+5000}','-limit','1','-af','ClusterId'],75).strip(),'history overlaps')
 args=['condor_submit','-single-cluster','-maxjobs','5000','-batch-name',label]
 rest=[f'sample={s}',f'optionsFile={tab}',f'submitNode={host}',f'codeDigest={code}',str(job)]
 with tempfile.TemporaryDirectory(prefix='lfjet29-')as td:
  f=Path(td)/'preview'
  cmd(args+['-dry-run',f]+rest)
  check_preview(f,s,ids)
  ads=f.read_text()
  submitC=Path('/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor')
  need(C.samefile(submitC),'unexpected control directory')
  for note in (str(submitC/'run_segment.py'),str(submitC/'macro'),code,'LFJet-pp-run29-ppg16v1',str(BASE)):
   need(note in ads,note)
  need(ads.count('--hittruth ')==5000 and ads.count('--trkr ')==5000,'missing hit input')
 proof=dict(host=host,label=label,code=code,sha256=sha(tab),job=sha(job),first=start,n=5000)
 write(receipt/'verified.json',proof)
 if dry:return
 need(not set(ids).intersection(files()|set(active())),'range overlaps')
 write(receipt/'request.json',dict(proof,start_time=time.time(),args=args+['-terse']+rest),True)
 z=cmd(args+['-terse']+rest,240)
 print('SUBMITTED',host,label,z.strip(),flush=True)
 write(receipt/'submitted.json',dict(proof,reply=z,submitted=time.time()),True)
 cl=re.search(r'(\d+)\.0\s*-\s*\1\.4999',z)
 need(cl,z)
 q=active()
 need(all(i in q and q[i][:2]==(int(cl[1]),i-start)for i in ids),'queue disagrees with submission, inspect receipts')
 print('Confirmed',cl[1],len(q),Counter(v[2] for v in q.values()),flush=True)
def status():
 q=active();done=files();need(all(0<=i<10000 for i in done|set(q)),'out of plan')
 info={'utc':datetime.now(timezone.utc).isoformat(),'host':host,'sample':s}
 for first in (FIRST,):
  sub=set(range(first,first+5000))
  qs={i:v for i,v in q.items() if i in sub}
  label=f'LFJet29-{s}-{first}-{first+4999}'
  receipt=C/'receipts'/label/'submitted.json'
  info[str(first)]={'submitted':receipt.exists(),'cluster':json.loads(receipt.read_text())['reply'].split('.')[0] if receipt.exists()else None,'published':len(done&sub),'in_queue':len(qs),'status':dict(Counter(v[2]for v in qs.values())),'missing':len(sub-done-set(qs)) if receipt.exists()else None,'examples':sorted(sub-done-set(qs))[:15]if receipt.exists()else []}
 if s=='Jet20GeV' and (C/'receipts/jet20_routing/moved.json').is_file():
  from jet20_routing import destinations,folder
  for start in (0,5000):
   part=info[str(start)]
   clusters={host:part['cluster']} if part['cluster'] else {}
   for dest in destinations:
    received=folder/f'{dest}-{start:06d}.submitted.json'
    if received.is_file():clusters[dest]=json.loads(received.read_bytes())['reply'].split('.')[0]
   replacement=folder/'redo_789107_on06/submitted.json'
   if not start and replacement.is_file():
    info06=json.loads(replacement.read_bytes())
    prev=json.loads((folder/'sphnxuser02-000000.submitted.json').read_bytes())
    need(info06['ids']==prev['ids'] and info06['inputs']==prev['table'] and info06['code']==code and info06['host']=='sphnxuser06' and info06['previous']==789107,replacement)
    need(clusters.pop('sphnxuser02')=='789107',prev['reply'])
    clusters['sphnxuser06']+=','+info06['reply'].split('.')[0]
    part['superseded']={'sphnxuser02':'789107'}
   part['by_host']=clusters
   if start==5000 and 'sphnxuser06' in clusters:
    data=json.loads((folder/'sphnxuser06-005000.submitted.json').read_bytes())
    need(set(clusters)=={'sphnxuser06'} and data['ids']==list(range(5000,10000)) and data['code']==code,'unexpected second batch')
    part['submitted']=True
    part['cluster']=','.join(clusters.values())
    lost=set(range(5000,10000))-done-set(q)
    part.update(missing=len(lost),examples=sorted(lost)[:15])
 print(json.dumps(info),flush=True)
 return info
if __name__=='__main__':
 action=sys.argv[1]
 if action=='preview':commit(int(sys.argv[2]) if len(sys.argv)>2 else FIRST,True)
 elif action=='launch':commit(FIRST)
 elif action=='status':status()
 elif action=='advance':status()
 else:raise ValueError(action)
