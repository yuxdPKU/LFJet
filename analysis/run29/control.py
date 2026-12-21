"""Condor driver. Run under run29.sh. Data processing stays in C++."""
from pathlib import Path
import csv, fcntl, hashlib, io, json, math, os, re, socket, subprocess, sys, tempfile, time

src=Path('/sphenix/user/xyu3/LFJet/analysis/run29')
data=src.parent/'out/merged_all_20261208/run3pp/calofitting'
base=Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')
windows={'MB':(0,10),'Jet10GeV':(10,14),'Jet12GeV':(14,21),'Jet20GeV':(21,32)}
campaigns={'wave1_20000':('wave1',5000),'full_40000':('full',10000)}
tools='lfjet_mc axes_plots report_panels control_panels conditional_migration edge_check pvz_counts compare_migration inclusive_closure post_data'.split()
host=socket.gethostname().split('.')[0]
if len(sys.argv)!=3 or sys.argv[1] not in ('check','advance','plan') or sys.argv[2] not in campaigns:
    sys.exit("Use ./run29.sh {plan,check,advance} {wave1_20000,full_40000}")
mode,tag=sys.argv[1:]
which,num=campaigns[tag]
out=src.parent/'out/MC/run29'/tag/'eta07'
lead=src.parent/'out/MC/run29_leading'/which
done=out/'checks'
jobs=out/'jobs'
result=data/'corrected/R04'/('run29_'+tag+'_eta07')
config=out/'run29.tsv'

def require(condition,reason):
    if not condition: raise RuntimeError(str(reason))

def valid(p):
    return p.is_file() and p.stat().st_size>0

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def publish(path,text):
    if path.exists():
        require(path.read_text()==text,'Input changed after freeze '+str(path))
        return
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(text)
    os.replace(tmp,path)

def exposure():
    csvpath=lead/'segments.csv'
    sums={k:v for v,k in map(str.split,(lead/'checked.sha256').read_text().splitlines())}
    raw=csvpath.read_bytes()
    require(hashlib.sha256(raw).hexdigest()==sums['segments.csv'],'Exposure checksum mismatch')
    lumi={s:{} for s in windows}
    for row in csv.DictReader(io.StringIO(raw.decode('ascii'))):
        sample,seg,n,L=row['sample'],int(row['segment']),int(row['events']),float(row['lumi_pb_inverse'])
        require(n==1000 and math.isfinite(L) and L>0 and seg not in lumi[sample],row)
        lumi[sample][seg]=L
    lines=['# Run 29 |eta_jet|<=0.7, |eta_V0|<1.1. Unrestricted leading R=0.4 truth jet for slicing.',
           '# Candidate [10,14) Jet10 window under study. No reconstructed pT cap.',
           '# '+sums['segments.csv']+'  '+str(csvpath),'# sample sigma_pb low high raw_cap use']
    for s,(lo,hi) in windows.items():
        require(sorted(lumi[s])==list(range(num)),s+' has unexpected segment coverage')
        sigma=num*1000/math.fsum(lumi[s].values())
        lines.append(f'{s} {sigma:.17g} {lo} {hi} - 1')
        for fold,r in [('all',range(num)),('train',range(0,num,2)),('test',range(1,num,2))]:
            L=math.fsum(lumi[s][k] for k in r)
            lines.append(f'#fold {s} {fold} {len(r)*1000} {L:.17g}')
    return '\n'.join(lines)+'\n'

shared=out.parents[1]/'match_registry'
production="53c5eec1e492af046b349c659c46caf61bda0fc71080239500bd79326f5c9ad0"
only=os.environ.get("LFJET_MATCH_ONLY","")
subjects=only.split(",") if only else list(windows)
require(len(set(subjects))==len(subjects) and set(subjects)<=set(windows),"Invalid matching sample selection")
if mode=="advance": require(host=="sphnxuser06","Advance Run29 offline jobs on sphnxuser06")

def verify_merge(sample):
    folder=base/sample/'merge'/tag
    ids=folder/'segment_list.txt'
    report=folder/'verified.json'
    if not valid(report): return None
    marker=json.loads(report.read_text())
    require(marker['sample']==sample and marker['tag']==tag and marker["code"]==production,report)
    require(ids.read_text().splitlines()==[f'{k:06d}' for k in range(num)],'Wrong segment IDs '+str(ids))
    sums={k:v for v,k in map(str.split,(folder/'snapshot.sha256').read_text().splitlines())}
    rows=(folder/'segments.jsonl').read_bytes().splitlines(keepends=True)
    require(len(rows)==num and hashlib.sha256(b"".join(rows)).hexdigest()==sums["segments.jsonl"]==marker["sha256"],folder)
    require(digest(ids)==sums["segment_list.txt"],ids)
    inputs=[f'{v}  {folder/k}' for k,v in sums.items()]
    for ch in ('mctruth','mc_track_match','jet_reco','pipi_reco','ppi_reco'):
        file=folder/f'all_{ch}_29.root'
        require(valid(file) and not file.is_symlink(),file)
        info=file.stat()
        require(marker['root'][file.name]==[info.st_size,info.st_mtime_ns],'Merged file changed after verification '+str(file))
        inputs.append(f'{info.st_size} {info.st_mtime_ns}  {file}')
    frozen='\n'.join(inputs)+'\n'
    if mode=='advance':publish(out/f'merge_inputs_{sample}.txt',frozen)
    return frozen,rows

def block(snapshot,sample,offset):
    root=base/sample/'match'/(snapshot+'_eta07')/f'matched_{offset:06d}_{offset+499:06d}.root'
    stamp=out.parents[1]/snapshot/'eta07/checks'/f'match_{sample}_{offset}.done'
    return root,stamp

def matching(sample,first,rows):
    # Each half has exactly one producing snapshot. Other snapshots reference
    # the same file only after the producer's validated publication and stamp.
    identity=dict(production=production,sample=sample,first=first,chunk=500,
        source=hashlib.sha256(b"".join(rows[first:first+5000])).hexdigest(),
        reader=digest(src/'mc/lfjet_mc'),worker=digest(src/'run29.sh'))
    name=f'match_{sample}_{first}'
    claim=shared/(name+'.json')
    if claim.exists():
        prior=json.loads(claim.read_text())
        producer=prior.pop('snapshot')
        require(prior==identity and producer in campaigns and first<campaigns[producer][1],
                'Different program or source manifests for '+str(claim))
    else:
        producer=tag
        if mode=='advance':
            for previous in campaigns:
                for i in range(first,first+5000,500):
                    if i>=campaigns[previous][1]:continue
                    root,marker=block(previous,sample,i)
                    require(not marker.exists() and not root.exists(),f'Unregistered existing match {root}')
            publish(claim,json.dumps(dict(snapshot=tag,**identity),sort_keys=True)+'\n')
    tasks=[]
    linked=0
    for offset in range(first,first+5000,500):
        origin,source_done=block(producer,sample,offset)
        target,target_done=block(tag,sample,offset)
        if valid(source_done):
            require(valid(origin) and not origin.is_symlink(),origin)
            if producer!=tag:
                if mode=='advance':
                    target.parent.mkdir(parents=True,exist_ok=True)
                    if not target.exists():os.link(origin,target)
                    require(not target.is_symlink() and target.samefile(origin),target)
                    publish(target_done,f'reused {producer} {source_done.read_text().strip()}\n')
                if valid(target_done):
                    require(not target.is_symlink() and target.samefile(origin),target)
                    linked+=1
                else:tasks.append(f'{sample} {offset} 500')
        else:tasks.append(f'{sample} {offset} 500')
    print(tag,name,'producer',producer,'ready',10-len(tasks),'reused',linked,flush=True)
    if tasks and producer==tag:dispatch('match',tasks,name)
    return not tasks

def prepare():
    cfg=exposure()
    binaries=[src/'mc'/t for t in tools]+[src/'run29.sh',src/'reapply.sh']
    for p in binaries:require(valid(p) and os.access(p,os.X_OK),p)
    if mode=='plan':
        print(cfg)
        return
    if mode=='advance':
        publish(config,cfg)
        publish(out/'programs.sha256',''.join(f'{digest(p)}  {p}\n' for p in binaries+[config]))

def submit_text(stage,items):
    memory={'match':4000,'analyze':7000,'data':4000}[stage]
    timeout={'match':15000,'analyze':33000,'data':2200}[stage]
    args='$(args)' if stage=='match' else ''
    queue='queue args from (\n'+'\n'.join(items)+'\n)\n' if stage=='match' else 'queue 1\n'
    return f"""universe = vanilla
notification = Never
initialdir = {src}
executable = {src}/run29.sh
arguments = {stage} {tag} {args}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
request_cpus = 1
request_memory = {memory}MB
request_disk = 2500MB
job_lease_duration = 3600
kill_sig = SIGTERM
periodic_hold = (JobStatus==2) && (JobCurrentStartDate>0) && (time()-JobCurrentStartDate>{timeout})
periodic_hold_reason = "LFJet Run 29 offline job exceeded time limit"
output = {jobs}/{stage}-{host}-$(ClusterId).$(ProcId).out
error = {jobs}/{stage}-{host}-$(ClusterId).$(ProcId).err
log = /tmp/lfjet-xyu3-run29-offline-{host}-$(ClusterId).log
+LFJetCampaign = "LFJet-run29-offline"
+LFJetSnapshot = "{tag}"
+LFJetStage = "{stage}"
"""+queue

def dry_run(stage,items):
    text=submit_text(stage,items)
    with tempfile.TemporaryDirectory(dir=jobs) as tmp:
        path=Path(tmp)/'check.job'
        path.write_text(text)
        subprocess.run(['condor_submit','-single-cluster','-maxjobs',str(len(items)),'-dry-run',str(Path(tmp)/'ads'),str(path)],check=True)
        if stage=='match':
            ads=(Path(tmp)/'ads').read_text()
            args=[l.split('=',1)[1].strip().strip('"') for l in ads.splitlines() if l.startswith('Args=')]
            require(args==[f'match {tag} '+item for item in items],('dry-run arguments',args))
    return text

def dispatch(stage,items,unit=None):
    unit=unit or stage
    print(tag,stage,'remaining',len(items))
    if mode=='plan':
        dry_run(stage,items)
        return
    receipt=jobs/(unit+'.receipt')
    pending=jobs/(unit+'.pending')
    if receipt.exists():
        print('submitted',receipt.read_text().strip())
        return
    require(not pending.exists(),f'Inspect uncertain prior submission {pending} before retrying')
    if mode=='check': return
    text=dry_run(stage,items)
    job=jobs/(unit+'.job')
    job.write_text(text)
    with pending.open('x') as f:f.write(f'{host} {time.time()}\n')
    batch='LFJet29-'+tag+'-'+unit
    p=subprocess.run(['condor_submit','-single-cluster','-maxjobs',str(len(items)),'-terse','-batch-name',batch,str(job)],stdout=subprocess.PIPE,check=True)
    ans=p.stdout.decode().strip()
    require(re.search(r'\b\d+\.\d+\b',ans),ans)
    publish(receipt,host+' '+ans+'\n')
    pending.unlink()
    print('submitted',host,ans)

def driver():
    prepare()
    if mode=="plan":
        for s in subjects:
            for first in range(0,num,5000):
                if first or tag=="wave1_20000":
                    dry_run('match',[f'{s} {i} 500' for i in range(first,first+5000,500)])
        if only:return
    else:
        ready=True
        combined=[]
        for s in subjects:
            result_merge=verify_merge(s)
            if not result_merge:
                print(tag,s,"waiting for verified merge")
                ready=False
                continue
            frozen,rows=result_merge
            combined.append(frozen)
            for first in range(0,num,5000):
                if not matching(s,first,rows):ready=False
        if only or not ready:return
        if mode=="advance":publish(out/'merge_inputs.txt',''.join(combined))
    if mode=='plan' or not valid(out/'analysis_complete_utc.txt'):
        dispatch('analyze',[''])
        if mode!='plan':return
    if mode!='plan':
        if valid(done/'data.done'):
            require(valid(result/'inputs.json'),'Missing data result')
            print(tag,'complete',result)
            return
        marker=data/'fit/eta07_published.json'
        if not valid(marker):
            print(tag,'MC ready, waiting for new eta07 data')
            return
        stamps=json.loads(marker.read_text())["sha256"]
        for k in ['R04/ks_fits.root','R04/lambda_fits.root']+[sub+sp+suffix+'/extra_data_fits.csv' for sp in ('Kshort','Lambda') for sub,suffix in [('R04/','_PC'),('inclusive/BC0/','_Inclusive')]]:
            require(digest(data/'fit'/k)==stamps[k],'Data checksum mismatch '+k)
    dispatch('data',[''])

if __name__=='__main__':
    jobs.mkdir(parents=True,exist_ok=True)
    done.mkdir(exist_ok=True)
    shared.mkdir(exist_ok=True)
    with (shared/'.submit.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        driver()
