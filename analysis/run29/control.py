"""Condor driver. Run under run29.sh. Data processing stays in C++."""
from pathlib import Path
import csv, fcntl, hashlib, io, json, math, os, re, socket, subprocess, sys, tempfile, time

src=Path('/sphenix/user/xyu3/LFJet/analysis/run29')
# Match the published fit selection before applying any Run 29 factors.
version = os.environ.get('LFJET_DATA_VERSION')
if not version:
    version = 'run3pp_ana591_final_20261221' if (src.parent/'out/data/run3pp_ana591_final_20261221/run3pp/calofitting/fit/eta07_published.json').is_file() else 'run3pp_ana591_preliminary_20261221'
if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', version):
    raise ValueError('Invalid LFJET_DATA_VERSION')
data=src.parent/'out/data'/version/'run3pp'
if not (data/'fit').is_dir() and (data/'calofitting/fit').is_dir():
    data=data/'calofitting'  # Read older published versions in place.
base=Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')
windows={'MB':(0,10),'Jet10GeV':(10,14),'Jet12GeV':(14,21),'Jet20GeV':(21,32)}
campaigns={'full_40000':('full',10000)}
tools='lfjet_mc axes_plots report_panels control_panels conditional_migration edge_check pvz_counts compare_migration inclusive_closure post_data'.split()
host=socket.gethostname().split('.')[0]
if len(sys.argv)!=3 or sys.argv[1] not in ('check','advance','plan') or sys.argv[2] not in campaigns:
    sys.exit("Use ./run29.sh {plan,check,advance} {full_40000}")
mode,tag=sys.argv[1:]
which,num=campaigns[tag]
out=src.parent/'out/MC/run29'/tag/'eta07_z10_20261226_59b481c9'
lead=src.parent/'out/MC/run29_leading'/which
done=out/'checks'
jobs=out/'jobs'
result=data/'corrected/R04'/('run29_'+tag+'_eta07_z10_59b481c9')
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
    lines=['# Run 29 |eta_jet|<=0.7, |eta_V0|<1.1. Unrestricted leading R=0.4 truth jet for slicing. Primary G4 production |z|<=10 cm and reco KFParticle |PV z|<=10 cm.',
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

shared=out/'match_registry'
production="59b481c90777ad4b75a680e6dfab63302df2a165a4e44ab2d29c5e4ad7c4065d"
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

def matching(sample,first,rows):
    name=f'match_{sample}_{first}'
    claim=shared/(name+'.json')
    batch_dir=base/sample/'match'/(tag+'_eta07_z10')
    # A separately completed merge/match DAG can also supply a verified input
    # manifest. Check every block and its production identity before reuse.
    if valid(out/'inputs.json') and valid(out/'efficiency_audit.json'):
        manifest=json.loads((out/'inputs.json').read_text())
        audit=json.loads((out/'efficiency_audit.json').read_text())
        require(manifest['code']==production==audit['production'] and
                manifest['base']==str(base) and audit['events']==40000000 and
                len(manifest['matches'])==audit['match_files']==80,'Wrong frozen inputs')
        blocks={(s,n):(size,mtime) for s,n,size,mtime in manifest['matches']}
        require(len(blocks)==80,'Duplicate frozen match blocks')
        for i in range(first,first+5000,500):
            f=batch_dir/f'matched_{i:06d}_{i+499:06d}.root'
            require(valid(f) and not f.is_symlink(),f)
            info=f.stat()
            require((info.st_size,info.st_mtime_ns)==blocks.get((sample,f.name)),
                    'Changed match input '+str(f))
        print(tag,name,'verified 10 frozen blocks',flush=True)
        return True
    identity=dict(production=production,sample=sample,first=first,chunk=500,snapshot=tag,variant="eta07_z10",
                  source=hashlib.sha256(b"".join(rows[first:first+5000])).hexdigest(),
                  reader=digest(src/'mc/lfjet_mc'),worker=digest(out/'match_worker_original.sh' if claim.exists() and (out/'match_worker_original.sh').is_file() else src/'run29.sh'))
    if claim.exists():require(json.loads(claim.read_text())==identity,'Changed match source or program '+str(claim))
    tasks=[]
    for i in range(first,first+5000,500):
        root=batch_dir/f'matched_{i:06d}_{i+499:06d}.root'
        marker=done/f'match_{sample}_{i}.done'
        if valid(marker):
            require(claim.is_file() and valid(root) and not root.is_symlink(),root)
        else:
            require(claim.exists() or not root.exists(),f'Unregistered match {root}')
            tasks.append(f'{sample} {i} 500')
    if mode=='advance' and not claim.exists():
        publish(claim,json.dumps(identity,sort_keys=True)+'\n')
    print(tag,name,'verified',10-len(tasks),flush=True)
    if tasks:dispatch('match',tasks,name)
    return not tasks

def ensure_tools(match):
    paths=[src/'mc/lfjet_mc',src/'run29.sh'] if match else [src/'mc'/name for name in tools]+[src/'run29.sh',src/'reapply.sh']
    for item in paths:require(valid(item) and os.access(item,os.X_OK),item)
    if mode=='advance':
        publish(out/('matcher.sha256' if match else 'programs.sha256'),''.join(f'{digest(p)}  {p}\n' for p in paths+[config]))

def prepare():
    cfg=exposure()
    if mode=='advance':publish(config,cfg)
    ensure_tools(True)
    if mode=='plan':print(cfg)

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
should_transfer_files = NO
request_cpus = 1
request_memory = {memory}MB
request_disk = 2500MB
job_lease_duration = 3600
kill_sig = SIGTERM
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)
periodic_hold = (JobStatus==2) && (JobCurrentStartDate>0) && (time()-JobCurrentStartDate>{timeout})
periodic_hold_reason = "LFJet Run 29 offline job exceeded time limit"
output = {jobs}/{stage}-{host}-$(ClusterId).$(ProcId).out
error = {jobs}/{stage}-{host}-$(ClusterId).$(ProcId).err
log = /tmp/lfjet-xyu3-run29-z10-{host}-$(ClusterId).log
+LFJetCampaign = "LFJet-run29-offline-z10"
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
    batch='LFJet29-Z10-59b481c9-'+tag+'-'+unit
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
                if first<num:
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
    if mode!='plan':ensure_tools(False)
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
        meta=json.loads(marker.read_text())
        require(meta.get('variant')=='eta07_z10' and meta.get('pv_branch')=='primary_vertex_z' and meta.get('pv_abs_max_cm')==10,'Wrong data PV window')
        stamps=meta["sha256"]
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
