#!/usr/bin/env python3
"""Run the pinned 79516 reference under the LFJet supervisor. No Condor submission."""
import argparse
import datetime
import difflib
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import socket
import subprocess
import tempfile
import time

REF = "da9d6bfcd9981aaf9417dc6cf37882bd02268a70"
RUN = 79516
HERE = Path(__file__).resolve().parent
UPSTREAM = Path("/sphenix/user/xyu3/MyFork/analysis")
PREFIX = "/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209"
MASK = "emb/mask/tpcdead_79516.txt"

def git_bytes(*args):
    return subprocess.check_output(["git", "-C", str(UPSTREAM), *args])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events",type=int,default=8)
    parser.add_argument("--segment",type=int,default=0)
    parser.add_argument("--chunk",type=int,default=0)
    args = parser.parse_args()
    if not (0 < args.events <= 200 and 0 <= args.segment < 100000 and 0 <= args.chunk < 5):
        parser.error("Check events, segment and chunk")
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    if git_bytes("rev-parse","HEAD").decode().strip()!=REF:
        raise RuntimeError("Review the upstream version before running a new commit")
    out = HERE / "out"
    out.mkdir(exist_ok=True)
    key = f"run{RUN}_s{args.segment:05d}_c{args.chunk}_n{args.events}_"
    session = Path(tempfile.mkdtemp(prefix=key,dir=out))
    print("Session",session,flush=True)
    ref = session / "TrkEmbedding"
    ref.mkdir()
    # Snapshot only the tracked TrkEmbedding files at REF. Never edit the original checkout.
    paths = git_bytes("ls-tree","-r","--name-only","-z",REF,"TrkEmbedding/").decode().split("\0")
    checks={}
    for name in filter(None,paths):
        dst=session/name
        dst.parent.mkdir(exist_ok=True,parents=True)
        data=git_bytes("show",REF+":"+name)
        dst.write_bytes(data)
        checks[name]=hashlib.sha256(data).hexdigest()
    mask=(ref/MASK).read_bytes()
    if len(set(mask.splitlines()))!=21138 or mask != git_bytes("show",REF+":TrkEmbedding/"+MASK):
        raise RuntimeError("Wrong TPC dead map")
    if not (ref/"emb/lut/fwd79516_static.root").read_bytes().startswith(b"root"):
        raise RuntimeError("Invalid distortion map")
    available=(ref/"emb/emb3/lists/all_79516.txt").read_text().splitlines()
    if [str(RUN),str(args.segment),str(args.chunk)] not in [v.split() for v in available]:
        raise RuntimeError("Requested chunk is not in the reference list")
    edits=[]
    for name in ("emb/emb3/job_emb.sh","emb/v2l/code/effemb3t.C"):
        p=ref/name
        src=p.read_text()
        if src.count(PREFIX)!=1:raise RuntimeError("Unexpected upstream path in "+name)
        patched=src.replace(PREFIX,str(ref))
        if name.endswith(".sh"):
            original='WK='+"$"+"{_CONDOR_SCRATCH_DIR:-/tmp/yz_emb_$$}/work"
            if patched.count(original)!=1:raise RuntimeError("Upstream working directory changed")
            patched=patched.replace(original,'WK="$LFJET_EMB_SESSION/work"')
            patched=patched.replace('2>&1 | grep "VTXDUMP2','2>&1 | tee "$WK/vertices.log" | grep "VTXDUMP2')
            patched=patched.replace('2>&1 | grep "EFFEMB','2>&1 | tee "$WK/eff_$k.log" | grep "EFFEMB')
        edits.extend(difflib.unified_diff(src.splitlines(True),patched.splitlines(True),fromfile=name,tofile=name))
        p.write_text(patched)
    (session/"reference.patch").write_text("".join(edits))
    job=ref/"emb/emb3/job_emb.sh"
    subprocess.run(["bash","-n",str(job)],check=True)
    cmd=["bash",str(job),str(RUN),str(args.segment),str(args.chunk),str(args.events),str(ref/"emb/emb.cfg"),"7"]
    env={k:v for k,v in os.environ.items() if not k.startswith(("SIM","EMB","EFF","LIO_","_CONDOR_"))}
    env.update(LFJET_EMB_SESSION=str(session),EMBOUT=str(session/"products"),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    info=dict(command=cmd,commit=REF,host=socket.gethostname(),start_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_sha256=checks,mask_pads=21138,settings=vars(args))
    meta=session/"run.json"
    meta.write_text(json.dumps(info,indent=2))
    start=time.monotonic()
    with (session/"console.log").open("w") as log:
        result=subprocess.run(cmd,cwd=session,env=env,stdout=log,stderr=subprocess.STDOUT)
    info.update(rc=result.returncode,wall_s=round(time.monotonic()-start,2))
    meta.write_text(json.dumps(info,indent=2))
    print("Worker status",info["rc"],"wall seconds",info["wall_s"],flush=True)
    for p in sorted((session/"products").rglob("log_*.txt")):
        print(p.read_text(errors="replace")[-2000:])
    raise SystemExit(result.returncode)

if __name__=="__main__":
    main()
