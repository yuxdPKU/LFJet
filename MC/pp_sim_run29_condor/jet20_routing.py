#!/usr/bin/env python3
"""Keep first-batch migration receipts and run the entire second Jet20 batch on 06."""
from pathlib import Path
import fcntl,json,os,re,sys,time,tempfile
from collections import Counter
sys.dont_write_bytecode=True
from campaign import C,BASE,P,host,cmd,write,sha,need,runner,D,code,job,check_preview
sample='Jet20GeV'
out=BASE/sample
folder=C/'receipts'/'jet20_routing'
folder.mkdir(exist_ok=True)
source='sphnxuser08'
destinations=('sphnxuser06','sphnxuser02')
cluster='732484'
def load(f):return json.loads(f.read_bytes())
def save(f,d):
 if f.exists():need(load(f)==d,f)
 else:write(f,d,True)
def tab(first):
 path=C/'inputs'/f'{sample}_{first:06d}.tsv'
 need(sha(path)==load(C/'lists.sha256.json')[path.name],path)
 rows=path.read_text().splitlines()
 need(len(rows)==5000 and all(int(l.split()[0])==i and len(l.split())==7 for i,l in enumerate(rows,first)),path)
 return rows
def marks():
 index=out/'merge/segments.jsonl'
 if index.exists():
  proof=load(out/'merge/full_40000/verified.json')
  need(proof['sample']==sample and proof['code']==code and proof['sha256']==sha(index),index)
  with index.open('rb')as stream:ids={json.loads(row)['segment'] for row in stream}
  need(ids==set(range(10000)),index)
  return ids
 return {int(f[:6])for f in os.listdir(out/'manifests') if re.fullmatch(r'\d{6}\.json',f)}
def menu():
 d={}
 for site in (source,*destinations):
  q=cmd(['condor_q','-name',site+'.sdcc.bnl.gov','xyu3','-constraint','LFJetCampaign=="LFJet-pp-run29" && LFJetSample=="Jet20GeV"','-af','ClusterId','ProcId','JobStatus','LFJetSegment','NumJobStarts','LFJetCode','LFJetSubmitNode'],60)
  for l in q.splitlines():
   cl,p,state,i,n,key,node=l.split();i=int(i)
   need(key==code and i not in d and site==node,(site,l))
   d[i]=(site,cl,int(p),int(state),int(n))
 return d
def split(ids):
 # The two schedulers with fast starts for this campaign. Use 60% on 06.
 return {h:[i for j,i in enumerate(ids) if destinations[int(j%5>=3)]==h]for h in destinations}
def confirm_source():
 need(host==source,host)
 rec=load(C/'receipts'/'LFJet29-Jet20GeV-0-4999'/'submitted.json')
 need(rec['code']==code and rec['reply'].strip()==cluster+'.0 - '+cluster+'.4999',rec)
 need(not (C/'receipts'/'LFJet29-Jet20GeV-5000-9999'/'request.json').exists(),'second wave was requested already')
def plan():
 confirm_source()
 candidates=folder/'proposed.json'
 if candidates.exists():return
 q=menu();done=marks()
 need(not (set(q)|done)-set(range(5000)) and set(range(5000))<=set(q)|done,'unexpected roster')
 ids=sorted(i for i,(node,cl,p,state,n)in q.items() if node==source and cl==cluster and p==i and state==1 and not n and i not in done)
 need(ids,'nothing to move')
 save(candidates,dict(source=source,cluster=cluster,digest=code,ids=ids,dest=split(ids),second=split(list(range(5000,10000)))))
 print('proposed',len(ids),'still active or done',5000-len(ids),flush=True)
def submit(first,preview=False):
 need(host in destinations,host)
 plan=load(folder/'proposed.json')
 need(plan['digest']==code,code)
 if preview: ids=plan['second' if first else 'dest'][host]
 else:
  allocation=load(folder/'moved.json')
  ids=allocation['second' if first else 'dest'][host]
 if first:
  # Supersedes the old 3000/2000 plan before either half was submitted.
  if host!='sphnxuser06':
   print('All second-wave Jet20 segments are assigned to sphnxuser06');return
  need(not (folder/'sphnxuser02-005000.request.json').exists(),'unexpected prior request')
  ids=list(range(5000,10000))
 if not ids:return
 name=f'{host}-{first:06d}'
 if preview:name=('dry-all06-' if first else 'dry-')+name
 receipt=folder/(name+'.submitted.json')
 if receipt.exists():
  old=load(receipt);need(old['ids']==ids and old['code']==code,receipt)
  print('submitted earlier',name,old['reply']);return
 request=folder/(name+'.request.json')
 need(not request.exists(),('unconfirmed request',request))
 need(sha(job)==D['job'] and sha(C/'run_segment.py')==D['worker'] and runner.live_code_digest(C/'macro')==code,'changed production')
 rows=tab(first)
 snippet=''.join(rows[i-first]+'\n' for i in ids)
 table=folder/(name+'.tsv')
 if table.exists():need(table.read_text()==snippet,table)
 else:
  with table.open('x')as f:f.write(snippet)
 rootargs=['condor_submit','-single-cluster','-maxjobs',str(len(ids)),'-batch-name','LFJet29-Jet20GeV-'+name]
 args=[f'sample={sample}',f'optionsFile={table}',f'submitNode={host}',f'codeDigest={code}',str(job)]
 with tempfile.TemporaryDirectory()as td:
  test=Path(td)/'preview'
  cmd(rootargs+['-dry-run',test]+args)
  check_preview(test,sample,ids)
  need(test.read_text().count('--hittruth ')==len(ids),'incomplete instructions')
 proof=dict(host=host,code=code,table=sha(table),ids=ids,first=first)
 if preview:save(receipt,dict(proof,reply='dry'));return
 q=menu();done=marks()
 if first:
  need((folder/'redo_789107_on06/submitted.json').is_file() and (folder/'redo_789107_on06/validated.json').is_file(),'verify replacement cluster 3091052 first')
  if not set(range(5000))<=done or any(i<5000 for i in q):print('waiting first batch',len(done&set(range(5000))));return
 need(not set(ids)&(set(q)|done),'target ID collision')
 need(not cmd(['condor_history','-constraint',f'Owner=="xyu3" && LFJetCampaign=="LFJet-pp-run29" && LFJetSample=="Jet20GeV" && LFJetSegment>={first} && LFJetSegment<{first+5000}','-limit','1','-af','ClusterId']).strip(),'previous local Jet20 jobs')
 write(request,dict(proof,time=time.time()),True)
 ans=cmd(rootargs+['-terse']+args,240)
 print('SUBMITTED',host,len(ids),ans,flush=True)
 write(receipt,dict(proof,reply=ans,time=time.time()),True)
 m=re.fullmatch(r'(\d+)\.0\s*-\s*\1\.(\d+)',ans.strip())
 need(m and int(m[2])+1==len(ids),ans)
 q=menu()
 need(all(q[i][:3]==(host,m[1],p)for p,i in enumerate(ids)),'incomplete queue response, inspect before retry')
 print('Confirmed',host,m[1],Counter(q[i][3]for i in ids),flush=True)
def move():
 confirm_source()
 plan=load(folder/'proposed.json')
 if (folder/'moved.json').exists():print('already moved');return
 for dest in destinations:
  for first,key in [(0,'dest'),(5000,'second')]:
   record=load(folder/f'dry-{dest}-{first:06d}.submitted.json')
   need(record['ids']==plan[key][dest] and record['code']==code,dest)
 q=menu();done=marks()
 ids=[i for i in plan['ids'] if i not in done and q.get(i)==(source,cluster,i,1,0)]
 need(ids and len(ids)<5000 and all(0<=i<5000 for i in ids),len(ids))
 receipt=folder/'move.request.json'
 need(not receipt.exists(),'prior uncertain move')
 pred=f'Owner=="xyu3" && ClusterId=={cluster} && LFJetSample=="Jet20GeV" && LFJetSubmitNode=="{source}" && LFJetCampaign=="LFJet-pp-run29" && LFJetCode=="{code}" && JobStatus==1 && NumJobStarts==0 && LFJetSegment==ProcId && member(ProcId,{{'+','.join(map(str,ids))+'})'
 checked=cmd(['condor_q','xyu3','-constraint',pred,'-af','ProcId'])
 eligible={int(x)for x in checked.splitlines()}
 need(eligible and eligible<=set(ids),len(eligible))
 write(receipt,dict(ids=ids,utc=time.time(),source=source,cluster=cluster),True)
 rs=cmd(['condor_rm','-reason','LFJet approved move of never-started Jet20 segments to 06 and 02','-constraint',pred],170)
 print('source reply',rs[:180],flush=True)
 for j in range(30):
  q=menu()
  if not any(q[i][3] in (1,3)for i in ids if i in q):break
  time.sleep(2)
 log=Path('/tmp')/f'lfjet-xyu3-run29-{host}-{cluster}.log'
 need(log.is_file() and not log.is_symlink() and log.stat().st_uid==os.getuid(),log)
 events=log.read_text(errors='replace')
 def records(n):return {int(x) for x in re.findall(r'^'+n+r' \(0*'+cluster+r'\.(\d+)\.0+\)',events,re.M)}
 removed=records('009')&set(ids)
 need(removed and not removed&(records('001')|records('005')|marks()|set(q)), 'inconsistent termination evidence')
 need(set(ids)-set(q)-marks()==removed,('missing confirmation',len(removed)))
 keep={site:[i for i in plan['dest'][site] if i in removed]for site in destinations}
 save(folder/'moved.json',dict(source=source,cluster=cluster,ids=sorted(removed),dest=keep,second=plan['second'],code=code))
 print('never started and removed',len(removed),{site:len(v) for site,v in keep.items()},flush=True)
def advance_local():
 if host not in destinations or not (folder/'moved.json').is_file():return
 with (folder/(host+'.lock')).open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX)
  for first in (0,5000):
   if first and host!='sphnxuser06':continue
   if not (folder/f'{host}-{first:06d}.submitted.json').is_file():
    if first and (not (folder/'redo_789107_on06/validated.json').is_file() or not set(range(5000))<=marks()):continue
    submit(first)
def main():
 with (C/'monitor'/'Jet20GeV.lock').open('a')as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  op=sys.argv[1]
  if op=='plan':plan()
  elif op=='test':
   for i in (0,5000):submit(i,True)
  elif op=='move':move()
  elif op=='advance':advance_local()
  elif op=='audit':
   q=menu();done=marks()
   print('queued',Counter((v[0],v[1],v[3])for v in q.values()))
   for i in (0,5000):
    group=set(range(i,i+5000))
    print(i,'published',len(group&done),'missing',len(group-set(q)-done))
  else:raise ValueError(op)
if __name__=='__main__':main()


