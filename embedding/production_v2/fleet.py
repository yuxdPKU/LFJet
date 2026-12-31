"""Bounded controllers. Use GPFS mailboxes and terminal Condor events for task ownership."""
from pathlib import Path as P
import os,sys,time,re,statistics,json,signal,uuid,socket,tempfile,subprocess as sp,fcntl,collections,shutil,hashlib
os.umask(0o077)
here=P(__file__).absolute().parent
os.chdir(here)
site=socket.gethostname().split('.')[0]
nodes=['sphnxuser03','sphnxuser02','sphnxuser04','sphnxuser06']
def read(f):return json.loads(f.read_text())
def put(p,x):
 t=p.with_suffix('.tmp'+str(os.getpid()))
 t.write_text(json.dumps(x,separators=(',',':')))
 t.replace(p)
def call(*args):
 c=sp.run(args,stdout=sp.PIPE,stderr=sp.STDOUT,text=True,timeout=60)
 if c.returncode:raise RuntimeError((args[0],c.returncode,c.stdout[-1000:]))
 return c.stdout.strip()
def signals(fn):
 for s in [signal.SIGINT,signal.SIGHUP,signal.SIGTERM]:signal.signal(s,fn)
def stop(*a):raise KeyboardInterrupt
def dispatch(key,delay,recent,old):
 alt=[n for n in nodes if n!=old]
 return min(alt,key=lambda n:(delay[n],recent[n],n))
def main():
 assert site in nodes
 phase,mode,tag=sys.argv[1:]
 assert phase in ('H','AB')and mode in ('check','live') and re.fullmatch('lfp2[a-zA-Z0-9_]+',tag)
 prod=P(P('store').read_text().strip())
 fleet=here/'control'/tag
 fleet.mkdir(parents=True,exist_ok=True)
 w=fleet/site
 w.mkdir()
 for k in ['in','sent','updates','processed']:(w/k).mkdir()
 batch=tag+'_'+site
 log=P(tempfile.mkdtemp(prefix='xyu3_'+batch+'_',dir='/tmp'))/'events.log'
 (w/'eventpath').write_text(str(log))
 start=time.time();deadline=start+(10800 if phase=='H' else 72*3600)
 run={};started={};active=set();done=set();delays=collections.deque(maxlen=200)
 offset=0;buffer='';pending_rm=set()
 def submit(path,chunk,dry=False):
  path.mkdir(exist_ok=True)
  assert chunk and len({r[0] for r in chunk})==len(chunk)
  for key,_ in chunk:assert re.fullmatch(r'H\d{5}|A\d{6}|B\d{6}_\d{3}',key)
  (path/'jobs').write_text(''.join(f'{key} {retry}\n'for key,retry in chunk))
  card=path/'work.sub'
  card.write_text(f"""universe = vanilla
initialdir = {path}
executable = {here}/slot.sh
arguments = $(task) $(retry)
output = {path}/$(task).out
error = {path}/$(task).err
log = {log}
notification = Never
should_transfer_files = NO
request_cpus = 1
request_memory = 5500MB
request_disk = 12000MB
job_lease_duration = 180
kill_sig = SIGTERM
kill_sig_timeout = 110
periodic_remove = (time() - QDate > 32500) || (JobStatus == 5) || (NumJobStarts > 1) || (RemoteWallClockTime > 17940)
on_exit_hold = (ExitBySignal =?= TRUE)
queue task,retry from {path}/jobs
""")
  if dry:
   call('condor_submit','-terse','-dry-run',str(path/'check.ad'),'-batch-name',batch,str(card))
   ad=(path/'check.ad').read_text()
   assert all(t in ad for t in [str(log),str(path),str(here/'slot.sh'),'PeriodicRemove','OnExitHold','RequestMemory','ShouldTransferFiles'])
   assert re.search('ShouldTransferFiles\\s*=\\s*"NO"',ad,re.I)
   assert all(f'{key} {retry}"'in ad for key,retry in chunk)
   return
  receipt=call('condor_submit','-terse','-batch-name',batch,str(card))
  (path/'receipt').write_text(receipt)
  ids=re.findall(r'(\d+)\.(\d+)',receipt)
  assert len(set(i[0] for i in ids))==1 and int(ids[0][1])==0 and int(ids[-1][1])+1==len(chunk),receipt
  cluster=int(ids[0][0]);tm=time.time()
  for i,(key,retry)in enumerate(chunk):
   jid=cluster,i
   run[jid]=(key,retry,tm,path);active.add(jid)
  with (w/'receipts').open('a')as f:print(int(tm),receipt,len(chunk),path.name,file=f)
  if len(run)==len(chunk):print('FIRST',site,receipt,flush=True)
 def update():
  nonlocal offset,buffer
  if not log.exists():return
  with log.open(errors='replace') as f:
   f.seek(offset);buffer+=f.read();offset=f.tell()
  parts=buffer.split('\n');buffer=parts.pop()
  msg=[]
  for line in parts:
   m=re.match(r'^(000|001|004|005|009|012) \((\d+)\.(\d+)\.\d+\) (\d+-\d+-\d+ \d+:\d+:\d+)',line)
   if not m:continue
   code,cl,pr,dt=m.groups();jid=int(cl),int(pr)
   if jid not in active:continue
   key,attempt,ts,path=run[jid]
   if code=='000':run[jid]=(key,attempt,time.mktime(time.strptime(dt,'%Y-%m-%d %H:%M:%S')),path)
   if code in ('001','004','012'):
    if code=='001' and jid not in started:delays.append(max(0,time.mktime(time.strptime(dt,'%Y-%m-%d %H:%M:%S'))-ts))
    started[jid]=code
   if code not in ('005','009'):continue
   active.remove(jid);done.add(jid)
   ok=success(key)
   err=path/(key+'.err')
   error='' if ok or not err.exists() else err.read_text(errors='replace')[-1200:]
   state='done' if ok else 'move' if code=='009' and jid in pending_rm and jid not in started else 'failed'
   msg.append([key,state,site,cl+'.'+pr,error])
  if msg:put(w/'updates'/str(time.time_ns()),msg)
 def success(key):
  return (prod/'hosts'/key[1:] /'H.ok').is_file() if key.startswith('H') else (prod/'done'/key).is_file()
 def expire():
  # Scope removal by owner, campaign, exact IDs and live schedd predicate.
  now=time.time()
  late=[j for j in active if j not in started and j not in pending_rm and now-run[j][2]>10800]
  for i in range(0,len(late),40):
   q=late[i:i+40]
   clause=' || '.join(f'(ClusterId=={c} && ProcId=={p})'for c,p in q)
   expr=f'Owner=="xyu3" && JobBatchName=="{batch}" && JobStatus==1 && (isUndefined(NumJobStarts) || NumJobStarts==0) && time()-QDate>10800 && ({clause})'
   reply=sp.run(['condor_rm','-constraint',expr,'-reason','LFJet idle over three hours'],capture_output=True,text=True,timeout=60)
   if reply.returncode:
    with (w/'migration_errors').open('a')as file:print(time.time(),reply.returncode,reply.stderr[:300],file=file)
    continue
   pending_rm.update(q)
 def write_status():
  now=time.time()
  waits=[max(0,now-run[j][2]) for j in active if j not in started]
  typical=statistics.median(delays)if delays else 0
  put(w/'status',dict(time=now,total=len(run),running=len(active)-len(waits),idle=len(waits),terminal=len(done),start_median=typical,wait=max(typical,statistics.median(waits) if waits else 0),oldest=max(waits,default=0),samples=len(delays)))
 def cleanup():
  signals(signal.SIG_IGN)
  expr=f'Owner=="xyu3" && JobBatchName=="{batch}"'
  def remaining():return call('condor_q','-constraint',expr,'-af','ClusterId','ProcId')
  if remaining():
   call('condor_rm','-constraint',expr)
   for i in range(30):
    time.sleep(6)
    if not remaining():break
   else:raise RuntimeError('CLEANUP FAILED '+expr)
  if log.exists():shutil.copyfile(log,w/'events.log')
  (w/'closed').touch()
 assert (here/'slot.sh').is_file()
 submit(w/'dry',[(k,0) for k in (['H79516']if phase=='H'else['A000000','B000000_000'])],True)
 print('PREFLIGHT',site,tag,flush=True)
 if mode=='check':return
 assert (here/'commit').exists() and (here/'published').read_text()==(here/'commit').read_text()
 lock=(here/(site+'.lock')).open('a')
 fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 signals(stop)
 try:
  writer=Coordinator(fleet,phase,prod,success)if site==nodes[0]else None
  while not (fleet/'finish').exists():
   if time.time()>deadline:raise TimeoutError(site)
   if (fleet/'stop').exists():raise RuntimeError('Peer stop')
   for request in sorted((w/'in').glob('*.ready')):
    path=w/'sent'/request.stem;payload=read(request)
    request.rename(request.with_suffix('.sent'))
    submit(path,payload)
   update();expire();write_status()
   if writer:writer.tick()
   time.sleep(22)
 except BaseException:
  (fleet/'stop').touch();raise
 finally:cleanup()
 print('CLOSED',site,len(run),len(done),flush=True)

class Coordinator:
 def __init__(self,root,phase,prod,success):
  self.f=root;self.phase=phase;self.prod=prod;self.last=0;self.start=time.time()
  self.jobs={'H'+k:{} for k in read(here/'design.json')}if phase=='H'else read(prod/'jobs.json')
  if phase=='AB':
   proof=read(prod/'verified.json')
   assert proof['inj']==1555936 and hashlib.sha256((prod/'jobs.json').read_bytes()).hexdigest()==proof['manifest']
  self.ok={k for k in self.jobs if success(k)}
  self.bad={};self.owner={};self.tries=collections.Counter();self.moved=collections.Counter()
  self.queue={k:collections.deque()for k in 'HAB'}
  for k,v in self.jobs.items():
   if k not in self.ok and ('parent' not in v or v['parent']in self.ok):self.queue[k[0]].append(k)
  self.high=0
 def tick(self):
  now=time.time()
  if not all((self.f/n/'status').exists()for n in nodes):
   if now-self.start>420:raise RuntimeError('Worker startup deadline')
   return
  status={n:read(self.f/n/'status')for n in nodes}
  if any(now-v['time']>420 for v in status.values()):raise RuntimeError('Controller heartbeat expired')
  delay={n:max(v["wait"],v["oldest"] if not v["samples"] else 0) for n,v in status.items()}
  load=collections.Counter(self.owner.values())
  move={}
  for n in nodes:
   w=self.f/n
   for p in sorted((w/'updates').glob('[0-9]*')):
    if not p.name.isdigit():continue
    for k,st,source,jid,error in read(p):
     assert self.owner.pop(k)==n==source
     load[n]-=1
     if st=='done':
      self.ok.add(k)
      for child in self.jobs[k].get('children',[]):
       if child not in self.ok:self.queue['B'].append(child)
     elif st=='move':
      new=dispatch(k,delay,load,n);self.moved[k]+=1
      with (self.f/'moves').open('a')as f:print(now,k,n,jid,new,json.dumps(delay),file=f)
      move[k]=new
     elif 'Cleanup verification failed' in error:raise RuntimeError('CLEANUP FAILED '+jid+' '+error)
     elif self.tries[k]<2 and not re.search('SyntaxError|AssertionError|NameError|TypeError|KeyError|ImportError|IndexError',error):
      self.tries[k]+=1;self.queue[k[0]].appendleft(k)
     else:self.bad[k]=[n,jid,error]
    p.rename(w/'processed'/p.name)
  if self.bad:put(self.f/'failures.json',self.bad)
  if len(self.bad)>max(5,len(self.jobs)//100):raise RuntimeError('Failure threshold')
  send={n:[]for n in nodes}
  def assign(k,n):
   assert k not in self.owner and k not in self.ok
   self.owner[k]=n;load[n]+=1
   send[n].append([k,self.tries[k]])
  for k,n in move.items():assign(k,n)
  since=now-self.start
  amax=320 if since<900 else 540 if since<1800 else 860
  # Pin total admitted work to 2,000 across the four schedds. B gets first access.
  for typ,cap,wave in [('B',2000,240),('H',94,48),('A',amax,60)]:
   n=min(cap-sum(x.startswith(typ) for x in self.owner),2000-len(self.owner),wave,len(self.queue[typ]))
   for _ in range(n):
    k=self.queue[typ].popleft()
    target=min(nodes,key=lambda x:load[x]+min(300,delay[x]/30))
    assign(k,target)
  for n,lst in send.items():
   if lst:put(self.f/n/'in'/(str(time.time_ns())+'.ready'),lst)
  self.high=max(self.high,sum(v['running']for v in status.values()))
  rep=dict(time=now,started=self.start,phase=self.phase,total=len(self.jobs),verified=len(self.ok),stages=dict(collections.Counter(k[0]for k in self.ok)),inflight=len(self.owner),running=sum(v['running']for v in status.values()),peak=self.high,queued=sum(v['idle']for v in status.values()),pending=sum(map(len,self.queue.values())),remaining=len(self.jobs)-len(self.ok),retry=sum(self.tries.values()),moves=sum(self.moved.values()),failed=len(self.bad),sites=status)
  put(self.f/'progress.json',rep)
  if now-self.last>300 or not self.owner:
   print('PROGRESS',self.phase,len(self.ok),len(self.jobs),rep['running'],rep['queued'],rep['retry'],rep['moves'],rep['failed'],flush=True);self.last=now
  if not self.owner:
   assert not any(self.queue.values())
   (self.f/'finish').touch()
if __name__=='__main__':main()
