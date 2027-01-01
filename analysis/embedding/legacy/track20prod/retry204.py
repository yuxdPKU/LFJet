#!/usr/bin/env python3
"""Run only an approved set of groups and enforce the campaign ceiling."""
from pathlib import Path as P
import tempfile,os,signal,subprocess as sp,sys,csv,json,time,shutil,re,collections,fcntl
os.umask(0o077)
base=P(__file__).resolve().parent
root=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01')
guard=base/'slot_guard.py'
units=root/'units'
def check(*cmd):
    q=sp.run(cmd,text=True,timeout=60,stderr=sp.STDOUT,stdout=sp.PIPE)
    if q.returncode:raise RuntimeError(q.stdout[-1500:])
    return q.stdout.strip()
def main():
    label,phase,part=sys.argv[1:4]; assert re.fullmatch('[A-Za-z0-9_]+',label)
    assert phase in ('1','2','3') and part in ['AB','A','B']
    ids=(root/f'units{phase}.txt').read_text().splitlines()
    if len(sys.argv)>4:
        chosen=sys.argv[4:]
        assert set(chosen)<=set(ids)
        ids=chosen
    assert ids and len(set(ids))==len(ids)
    if phase=='2':assert (root/'results1/summary.json').exists()
    if phase=='3':assert (root/'results2/summary.json').exists()
    for i in ids:assert re.fullmatch(r'u\d+',i) and (units/i/'events.csv').exists()
    logs=root/'batches'
    logs.mkdir(exist_ok=True)
    top=logs/label;top.mkdir()
    name='LFJetT20-'+label;expr=f'Owner=="xyu3" && JobBatchName=="{name}"'
    def active():
        for trial in range(5):
            try:return check('condor_q','-constraint',expr,'-af','ClusterId','ProcId','JobStatus').splitlines()
            except Exception:
                if trial==4:raise
                time.sleep(10)
    assert not active()
    assert ids==['u00204'] and label=='repair1b'
    origin=logs/'initial43'
    assert ids==(origin/'A_missing.txt').read_text().splitlines()
    bs=list(origin.glob('B*/units.txt'))
    assert len(bs)==1 and ids[0] not in bs[0].read_text().splitlines()
    locks=[]
    for unit in sorted(ids):
        f=(units/unit/'retry.lock').open('a')
        fcntl.flock(f,fcntl.LOCK_NB|fcntl.LOCK_EX);locks.append(f)
    logdir=PathTemp=P(tempfile.mkdtemp(prefix=name,dir='/tmp'))
    (top/'logdir').write_text(str(logdir))
    runner=top/'slot.sh'
    runner.write_text(f"""#!/bin/bash
set -eu
umask 077
ulimit -c 0
exec /usr/bin/python3 -B {guard} --timeout 17700 -- /bin/bash --norc {base}/run.sh "$1" "$2"
""");runner.chmod(0o700)
    def submit(step,lst):
        p=top/(step+str(time.time_ns()));p.mkdir()
        (p/'units.txt').write_text(''.join(x+'\n'for x in lst))
        card=p/'work.sub'
        card.write_text(f"""universe = vanilla
initialdir = {p}
executable = {runner}
arguments = {step} $(task)
output = {p}/$(task).out
error = {p}/$(task).err
log = {logdir}/{step}.log
notification = Never
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
request_cpus = 1
request_memory = 4096MB
request_disk = 3000MB
job_lease_duration = 180
kill_sig = SIGTERM
kill_sig_timeout = 50
periodic_remove = (time() - QDate > 34000) || (JobStatus == 5) || (NumJobStarts > 1) || (RemoteWallClockTime > 17950)
queue task from {p}/units.txt
""")
        with (logs/'count.txt').open('a+') as f:
            fcntl.flock(f,fcntl.LOCK_EX)
            f.seek(0);used=sum(int(x.split()[0]) for x in f)
            assert used+len(lst)<=10000
            f.write(f'{len(lst)} {label} {p.name}\n')
        receipt=check('condor_submit','-terse','-batch-name',name,str(card))
        (p/'receipt').write_text(receipt)
        print(step,receipt,flush=True)
    def stop(*_):raise KeyboardInterrupt
    for s in [signal.SIGHUP,signal.SIGTERM,signal.SIGINT]:signal.signal(s,stop)
    start=time.monotonic()
    try:
        for step in part:
            pending=[i for i in ids if not (units/i/(step+'.ok')).exists()]
            if step=='B':pending=[i for i in pending if (units/i/'A.ok').exists()]
            if pending:submit(step,pending)
            while pending:
                state=active()
                (top/'state').write_text('\n'.join(state))
                if not state:break
                if time.monotonic()-start>71000:raise TimeoutError(name)
                time.sleep(45)
            if (logdir/(step+'.log')).exists():shutil.copyfile(logdir/(step+'.log'),top/(step+'.log'))
            bad=[i for i in ids if not (units/i/(step+'.ok')).exists()]
            (top/(step+'_missing.txt')).write_text('\n'.join(bad))
            print('verified',step,len(ids)-len(bad),'failed',len(bad),bad[:8],flush=True)
    finally:
        for s in [signal.SIGHUP,signal.SIGTERM,signal.SIGINT]:signal.signal(s,signal.SIG_IGN)
        if active():
            check('condor_rm','-constraint',expr)
            for i in range(80):
                if not active():break
                time.sleep(2)
        if active():raise RuntimeError('CLEANUP FAILED '+name)
        (top/'closed').touch()
    if bad:raise SystemExit(1)
if __name__=='__main__':main()
