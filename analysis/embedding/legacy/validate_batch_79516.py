#!/usr/bin/env python3
"""Run one synchronous, bounded Condor validation for inclusive Run 79516."""
from pathlib import Path
import time, os, subprocess as sp, tempfile, sys, json, signal, re
from run_reference import HERE, REF, UPSTREAM, git_bytes

def submit():
    os.umask(0o077)
    assert git_bytes("rev-parse", "HEAD").decode().strip()==REF
    root = HERE / "out"
    guard = HERE.parents[2] / "MC/pp_sim_run29_condor/run_guarded.py"
    assert guard.is_file() and root.is_dir()
    allowed = {(int(j), int(k)) for run,j,k in (row.split() for row in (UPSTREAM / "TrkEmbedding/emb/emb3/lists/all_79516.txt").read_text().splitlines()) if run=="79516"}
    segs = sorted(j for j,k in allowed if k==0 and j>0)
    plan = []
    base = Path("/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001")
    for i in range(90):
        j = segs[i*len(segs)//90]
        k = (i-j)%3
        assert (j,k) in allowed
        for part in ["DST_COMBINED", "DST_TRKR_TRACKS"]:
            path = base / part / "run_00079500_00079600" / f"{part}_run3pp_ana581_2026p005_v001-00079516-{j:05d}.root"
            assert path.stat().st_size > 0
        plan.append((j,k))
    assert len(set(j for j,k in plan))==90
    d = Path(tempfile.mkdtemp(prefix="bc0_run79516_",dir=root))
    name = "LFJet-"+d.name
    (d/"plan.json").write_text(json.dumps(plan))
    wrapper = d/"worker.sh"
    wrapper.write_text(f"""#!/bin/bash
set -eu
umask 077
cd {HERE}
exec /usr/bin/python3 -B {guard} --timeout 4550 -- /usr/bin/python3 -B -u {HERE}/run_reference.py --events 64 --segment "$1" --chunk "$2"
""")
    wrapper.chmod(0o700)
    logdir=Path(tempfile.mkdtemp(prefix=name+"_",dir="/tmp"))
    (d/"logpath.txt").write_text(str(logdir/"events.log"))
    card = d/"validation.job"
    card.write_text(f"""universe = vanilla
initialdir = {d}
executable = {wrapper}
arguments = $(segment) $(chunk)
output = {d}/task_$(Process).out
error = {d}/task_$(Process).err
log = {logdir}/events.log
notification = Never
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
request_memory = 4608MB
request_disk = 3500MB
request_cpus = 1
kill_sig = SIGTERM
kill_sig_timeout = 30
job_lease_duration = 180
periodic_remove = (time() - QDate > 5000) || (JobStatus == 5) || (NumJobStarts > 1)
queue segment,chunk from (
""" + "".join(f"{s} {k}\n" for s,k in plan) + ")\n")
    print("VALIDATION",d,flush=True)
    if "--run" not in sys.argv: return
    constraint = f'Owner == "xyu3" && JobBatchName == "{name}"'
    def check(*args):
        p = sp.run(args, cwd=d, text=True, stdout=sp.PIPE,stderr=sp.STDOUT,timeout=30)
        if p.returncode: raise RuntimeError(p.stdout[-1400:])
        return p.stdout.strip()
    def active():
        return check('condor_q','-constraint',constraint,'-af','ClusterId','ProcId','JobStatus').splitlines()
    if active(): raise RuntimeError("This private batch name is in use")
    def stop(*_): raise KeyboardInterrupt()
    for sig in (signal.SIGINT,signal.SIGTERM,signal.SIGHUP):signal.signal(sig, stop)
    try:
        receipt = check("condor_submit","-terse","-batch-name",name,str(card))
        print("CLUSTER",receipt,flush=True)
        (d/"receipt.txt").write_text(receipt)
        assert re.search(r"(\d+)\.0\s*-\s*\1\.89", receipt)
        start=time.monotonic()
        while time.monotonic()-start<5070:
            rows=active()
            (d/"state.txt").write_text("\n".join(rows))
            if not rows:break
            if any(x.endswith(' 5') for x in rows): raise RuntimeError("Held job in the validation")
            time.sleep(30)
    finally:
        for sig in (signal.SIGINT,signal.SIGTERM,signal.SIGHUP):signal.signal(sig,signal.SIG_IGN)
        if active():
            print(check('condor_rm','-constraint',constraint))
            for k in range(60):
                if not active():break
                time.sleep(2)
        if active():raise RuntimeError("CLEANUP FAILED "+name)
        print("No remaining jobs for",name,flush=True)
    if (logdir/"events.log").exists(): (d/"events.log").write_bytes((logdir/"events.log").read_bytes())
    success=[]
    for i in range(90):
        out=d/f"task_{i}.out"
        if out.exists() and 'Worker status 0 wall seconds' in out.read_text(errors="replace"):
            success.append(i)
    print("Successful worker exits", len(success), "missing", sorted(set(range(90))-set(success)))
    if len(success)!=90:sys.exit(1)
if __name__=="__main__":
    submit()
