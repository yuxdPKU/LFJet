#!/usr/bin/env python3
"""Check event identity and the two streams in a completed run-79516 validation."""
from pathlib import Path
import csv, re, sys, os, subprocess, tempfile, json, statistics, collections, resource
from run_reference import REF, HERE

def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    if sys.argv[1]=="--worker":
        import audit_reference
        out=Path(sys.argv[2])
        rows=[]
        for path in map(Path,json.loads((out/'sessions.json').read_text())):
            old=sys.argv
            try:
                print("Checking",path,flush=True)
                sys.argv=[str(HERE/'audit_reference.py'),str(path)]
                audit_reference.main()
            finally:
                sys.argv=old
            row=json.loads((path/'audit.json').read_text())
            assert row["rc"]==0 and row["commit"]==REF and not row["warnings"]
            assert row["emb_entries"]+len(row["missing_reco"])==64
            lost=set(row["missing_reco"])
            with (path/"events.csv").open() as h:
                table=list(csv.DictReader(h))
            assert len(table)==64
            for lane in ("0","x"):
                row["missing_valid_"+lane]=sum(int(t["seq"]) in lost and int(t["valid_"+lane])==1 for t in table)
                row["missing_fid_"+lane]=sum(int(t["seq"]) in lost and int(t["valid_"+lane])==1 and int(t["fid_"+lane])==1 for t in table)
            assert row["0"]["pid"]==row["x"]["pid"]
            logs=[(path/"work"/sub/"log_sim.txt").read_text(errors="replace") for sub in ("s0","sx")]
            row["hot_name"]=[int("INTT_Hotmap" in a) for a in logs]
            row["hot_file"]=[int("INTT_HotMap" in a) for a in logs]
            rows.append(row)
            (out/"audits.json").write_text(json.dumps(rows,indent=1))
        return
    d=(HERE/"out"/sys.argv[1]).resolve()
    assert d.parent==(HERE/"out").resolve() and d.name.startswith("bc0_run79516_")
    plan=json.loads((d/"plan.json").read_text())
    completed=[]
    for i,(s,k) in enumerate(plan):
        log=d/f"task_{i}.out"
        if not log.exists(): continue
        data=log.read_text()
        if 'Worker status 0 wall seconds' not in data: continue
        session=Path(next(a.split()[1] for a in data.splitlines() if a.startswith("Session "))).resolve()
        assert session.parent==d.parent and session.name.startswith(f"run79516_s{s:05d}_c{k}_n64_")
        completed.append(str(session))
    assert len(set(completed))==len(completed)>0
    dest=Path(tempfile.mkdtemp(dir=d,prefix="verified_"))
    (dest/"sessions.json").write_text(json.dumps(completed,indent=1))
    print("Reading",len(completed),"of",len(plan),dest,flush=True)
    command='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 >/dev/null || exit 1;exec python3 -B -u "$@"'
    with (dest/"audit.log").open("w") as log:
        p=subprocess.run(["bash","--norc","-c",command,"check",str(Path(__file__).resolve()),"--worker",str(dest)],cwd=dest,stdout=log,stderr=subprocess.STDOUT)
    if p.returncode:
        print((dest/"audit.log").read_text(errors="replace")[-1250:])
        sys.exit(p.returncode)
    rows=json.loads((dest/"audits.json").read_text())
    assert len(rows)==len(completed)
    print("Audited blocks",len(rows))
    print("Totals",{k:sum(row[k] for row in rows) for k in ('events','emb_entries','tracks','vertices','pipi','ppi','missing_valid_0','missing_valid_x','missing_fid_0','missing_fid_x')})
    for lane in ('0','x'):
        print(lane,{k:sum(row[lane][k] for row in rows) for k in ('targets','den_vtx','num_vtx')})
    print("Log name occurrences",{key:sum(sum(row[key]) for row in rows) for key in ("hot_name","hot_file")})
    print("Wall seconds min / mean / max", min(row["wall_s"] for row in rows),statistics.mean(row["wall_s"] for row in rows),max(row["wall_s"] for row in rows))
if __name__=="__main__":main()
