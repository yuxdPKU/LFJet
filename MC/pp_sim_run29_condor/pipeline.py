#!/usr/bin/env python3
"""Advance the current Run 29 sample, then its two independent merge snapshots."""
from pathlib import Path
import json,sys,os,hashlib,time,re,fcntl,datetime,tempfile
sys.dont_write_bytecode=True
from campaign import cmd,C,P,s,PLAN,BASE,out,host,status,commit,code,inputs,sha,need,write,runner,validated
M=C/'merge'
N={'wave1_20000':5000,'full_40000':10000}
def put(path,raw):
 if path.is_file():
  need(path.read_bytes()==raw,('refuse to replace',path))
  return
 with tempfile.NamedTemporaryFile(dir=path.parent,delete=False)as f:
  f.write(raw);f.flush();os.fsync(f.fileno())
 tmp=Path(f.name)
 try:os.link(tmp,path)
 finally:tmp.unlink()
def submit(tag,folder,preview):
 n=N[tag]
 job=M/'condor.job'
 desc=['-append',f'+LFJetCode = "{code}"',f'sample={s}',f'tag={tag}',str(job)]
 batch='LFJet29-merge-'+tag+'-'+s
 head=['condor_submit','-single-cluster','-maxjobs','7','-batch-name',batch]
 with tempfile.TemporaryDirectory()as td:
  path=Path(td)/'dryrun'
  cmd(head+['-dry-run',path]+desc)
  text=path.read_text()
  args=[l.split('=',1)[1].strip().strip('"')for l in text.splitlines()if l.startswith('Args=')]
  need(args==[f'{s} {ch} {tag}' for ch in runner.CHANNELS],('args',args))
  print('verified merge submit',host,batch,len(args),flush=True)
 if preview:return
 constraint=f'Owner=="xyu3" && LFJetCampaign=="LFJet-merge-run29" && LFJetTag=="{tag}" && LFJetSample=="{s}" && LFJetCode=="{code}"'
 for q in (['condor_q','xyu3'],['condor_history','-limit','1']):
  need(not cmd(q+['-constraint',constraint,'-af','ClusterId']).strip(),'prior merge found')
 need(not any(folder.glob('all_*_29.root')),'existing files without receipt')
 write(folder/'request.json',dict(host=host,tag=tag,sample=s,utc=time.time(),digest=code),True)
 answer=cmd(head+['-terse']+desc)
 write(folder/'submitted.json',dict(host=host,tag=tag,sample=s,utc=time.time(),reply=answer),True)
 need(re.search(r'(\d+)\.0\s*-\s*\1\.6',answer),answer)
 print('merge submitted',batch,answer,flush=True)
def checkpoint(tag,preview=False):
 start=N[tag]-5000
 cache=C/'index_cache'/s
 target=cache/tag
 (target/'log').mkdir(parents=True,exist_ok=True)
 paths=[cache/f'{i:06d}.jsonl'for i in range(start,start+5000,250)]
 if (target/'submitted.json').is_file() and not preview:
  present=sum(f.is_file() for f in paths)
  print('Indexed',s,tag,present,'of',len(paths),flush=True)
  return present==len(paths)
 need(not (target/'request.json').exists() or preview,'inspect uncertain index request')
 request=target/'index.job'
 config=f"""universe = vanilla
notification = Never
initialdir = {target}
executable = {C}/merge/index_part.sh
arguments = {s} $(first)
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
request_cpus = 1
request_memory = 1024MB
request_disk = 500MB
priority = 22
kill_sig = SIGTERM
periodic_hold = (JobStatus==2) && (JobCurrentStartDate>0) && (time()-JobCurrentStartDate>23400)
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)
output = {target}/log/$(first)-$(ClusterId).$(ProcId).out
error = {target}/log/$(first)-$(ClusterId).$(ProcId).err
log = /tmp/lfjet-xyu3-index29-{s}-{tag}-$(ClusterId).log
+LFJetCampaign = "LFJet-index-run29"
+LFJetTag = "{tag}"
+LFJetSample = "{s}"
+LFJetFirst = $(first)
+LFJetCode = "{code}"
queue first from (
"""+''.join(str(i)+'\n'for i in range(start,start+5000,250))+')\n'
 put(request,config.encode())
 basecmd=['condor_submit','-single-cluster','-maxjobs','20','-batch-name',f'LFJet29-index-{tag}-{s}']
 with tempfile.TemporaryDirectory()as td:
  ads=Path(td)/'ads'
  cmd(basecmd+['-dry-run',ads,request])
  args=[l.split('=',1)[1].strip().strip('"')for l in ads.read_text().splitlines()if l.startswith('Args=')]
  need(args==[f'{s} {i}'for i in range(start,start+5000,250)],('index arguments',args))
  print('index dry-run',s,tag,len(args),flush=True)
 if preview:return False
 constraint=f'Owner=="xyu3" && LFJetCampaign=="LFJet-index-run29" && LFJetTag=="{tag}" && LFJetSample=="{s}" && LFJetCode=="{code}"'
 for q in (['condor_q','xyu3'],['condor_history','-limit','1']):
  need(not cmd(q+['-constraint',constraint,'-af','ClusterId']).strip(),'prior index found')
 need(not any(f.exists() for f in paths),'preexisting index parts')
 write(target/'request.json',dict(host=host,tag=tag,sample=s,utc=time.time(),digest=code),True)
 ans=cmd(basecmd+['-terse',request])
 write(target/'submitted.json',dict(host=host,tag=tag,sample=s,utc=time.time(),reply=ans),True)
 need(re.search(r'(\d+)\.0\s*-\s*\1\.19',ans),ans)
 print('index submitted',tag,ans,flush=True)
 return False
def merge(tag,preview=False):
 n=N[tag]
 folder=out/'merge'/tag
 (folder/'log').mkdir(exist_ok=True,parents=True)
 if preview:
  checkpoint(tag,True);return submit(tag,folder,True)
 if (folder/'verified.json').exists():return True
 if not (folder/'submitted.json').exists():
  need(not (folder/'request.json').exists(),'inspect unconfirmed merge receipt')
  if not checkpoint(tag):return False
  chunks=[C/'index_cache'/s/f'{i:06d}.jsonl' for i in range(0,n,250)]
  if not all(f.is_file() for f in chunks):return False
  idx=folder/'segments.jsonl'
  if not idx.exists():put(idx,b''.join(f.read_bytes() for f in chunks))
  cmd(['bash','-c','source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null && exec "$1" "$2" --index "$3"','idx',M/'run29_merge',out,tag],350)
  hashes={}
  for start in range(0,n,5000):
   rows=inputs(start).read_text().splitlines()
   for j,l in enumerate(rows):hashes[start+j]=dict(zip(runner.STREAMS,l.split()[1:]))
  count=0
  with idx.open()as fp:
   for j,l in enumerate(fp):
    obj=json.loads(l)
    need(obj['sample']==s and obj['segment']==j and obj['inputs']==hashes[j] and obj['code_digest']==code and obj['events']==1000 and obj['run']==29,idx)
    count+=1
  need(count==n,'index length')
  put(folder/'segment_list.txt',''.join(f'{i:06d}\n'for i in range(n)).encode())
  put(folder/'snapshot.sha256',(sha(idx)+'  segments.jsonl\n'+sha(folder/'segment_list.txt')+'  segment_list.txt\n').encode())
  submit(tag,folder,False)
 files=[folder/f'all_{ch}_29.root' for ch in runner.CHANNELS]
 present=[f for f in files if f.is_file() and f.stat().st_size>0]
 print('merge',tag,s,len(present),'of',len(files),flush=True)
 if len(present)<len(files):return False
 # Each file is published by the C++ writer only after closing and reopening its full segment index.
 validated_files={f.name:[f.stat().st_size,f.stat().st_mtime_ns]for f in files}
 write(folder/'verified.json',dict(host=host,sample=s,tag=tag,sha256=sha(folder/'segments.jsonl'),code=code,root=validated_files,time=time.time()),True)
 return True
def main():
 from campaign import FIRST,files
 action=sys.argv[1]
 need(action in ('advance','status','preview'),'use advance, status or preview')
 status()
 if action=='status':return
 need(FIRST==0,'Run the merge from the first node assigned to this sample')
 if action=='preview':
  for tag in N:merge(tag,True)
  return
 with (C/'monitor'/(s+'.lock')).open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  if files()!=set(range(10000)):
   print('Awaiting 10000 published reconstruction manifests')
   return
  active=cmd(['condor_q','-global','xyu3','-constraint',f'LFJetCampaign=="LFJet-pp-run29" && LFJetSample=="{s}" && LFJetCode=="{code}"','-af','ClusterId'])
  need(not active.strip(),'Reconstruction jobs still active')
  if merge('wave1_20000'):merge('full_40000')
if __name__=='__main__':main()
