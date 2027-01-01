#!/usr/bin/env python3
"""Run one supervised stage. Each task uses a private directory and the LFJet process guard."""
import os,re,json,sys,signal,subprocess as sp,tempfile,time
from pathlib import Path
base=Path(__file__).resolve().parent.parent
def launch(out,stage,tasks):
    assert re.fullmatch(r"[a-zA-Z0-9_]+",stage)
    guard=base.parents[2]/"MC/pp_sim_run29_condor/run_guarded.py"
    assert guard.is_file() and 0<len(tasks)<=2000
    d=out/stage
    d.mkdir()
    name="LFJet-"+out.name+"-"+stage
    logdir=Path(tempfile.mkdtemp(prefix=name+"_",dir="/tmp"))
    (d/'tasks.json').write_text(json.dumps(tasks,indent=2))
    (d/'logdir').write_text(str(logdir))
    sh=d/"runner.sh"
    sh.write_text(f"""#!/bin/bash
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -c 0
cd "{out}/$1"
exec /usr/bin/python3 -B {guard} --timeout 9100 -- /bin/bash --norc ./{stage}.sh
""")
    sh.chmod(0o700)
    card=d/'job.sub'
    card.write_text(f"""universe = vanilla
initialdir = {d}
executable = {sh}
arguments = $(task)
output = {d}/$(Process).out
error = {d}/$(Process).err
log = {logdir}/condor.log
notification = Never
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
request_memory = 4500MB
request_disk = 3000MB
request_cpus = 1
kill_sig = SIGTERM
kill_sig_timeout = 40
job_lease_duration = 180
periodic_remove = (time() - QDate > 15000) || (JobStatus == 5) || (NumJobStarts > 1)
queue task from (
"""+'\n'.join(tasks)+'\n)\n')
    def check(*cmd):
        res=sp.run(cmd,text=True,cwd=d,stdout=sp.PIPE,stderr=sp.STDOUT,timeout=40)
        if res.returncode:raise RuntimeError(res.stdout[-700:])
        return res.stdout.strip()
    expr=f'Owner == "xyu3" && JobBatchName == "{name}"'
    def active():return check("condor_q","-constraint",expr,"-af","ClusterId","ProcId","JobStatus").splitlines()
    def stop(*_):raise KeyboardInterrupt
    if active():raise ValueError("Duplicate stage")
    for s in [signal.SIGHUP,signal.SIGINT,signal.SIGTERM]:signal.signal(s,stop)
    try:
        receipt=check("condor_submit","-terse","-batch-name",name,str(card))
        print(receipt,flush=True)
        (d/"receipt").write_text(receipt)
        start=time.monotonic()
        while time.monotonic()-start<15090:
            rows=active()
            (d/"state").write_text("\n".join(rows))
            if not rows:break
            time.sleep(35)
    finally:
        for s in [signal.SIGHUP,signal.SIGINT,signal.SIGTERM]:signal.signal(s,signal.SIG_IGN)
        if active():
            check("condor_rm","-constraint",expr)
            for i in range(60):
                if not active():break
                time.sleep(2)
        if active():raise RuntimeError("CLEANUP FAILED "+name)
        print("Verified empty queue for",name)
    log=logdir/"condor.log"
    if log.exists():(d/"condor.log").write_bytes(log.read_bytes())
    failed=[t for t in tasks if not (out/t/(stage+".ok")).exists()]
    print("Stage",stage,"complete",len(tasks)-len(failed),"failed",failed[:12],flush=True)
    if failed:raise SystemExit(1)

if __name__=='__main__':
    os.umask(0o077)
    launch(Path(sys.argv[1]).resolve(),sys.argv[2],sys.argv[3:])
