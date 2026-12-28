#!/usr/bin/env python3
"""Run the frozen ana.591 jet-only host selection under a process-group supervisor."""
import csv, hashlib, json, os, subprocess, tempfile, sys, resource
from pathlib import Path

work = Path(__file__).resolve().parent
lf = work.parent
version = "run3pp_ana591_preliminary_20261221"
raw = Path("/sphenix/u/xyu3/hftg01/LFJet/run3pp")
merge = raw/"merge"/version
matched = raw/"match"/version
analysis = lf/"analysis"
snapshot = lf/"log/lfseed591_20261218"/version/"source"

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    key=analysis/"out/data"/version/"inputs.json"
    source=json.loads(key.read_text())
    assert str(merge)==source["merge"] and str(matched)==source["matched"]
    files={int(f.stem.split("_")[-1]):f for f in merge.glob("all_jet_reco_*.root")}
    assert len(files)==source["runs"] and files.keys()=={int(f.stem.split("_")[-1]) for f in matched.glob("v0_jet_matched_*.root")}
    runs=sorted(files)
    if len(sys.argv)>1:
        runs=sorted(set(map(int,sys.argv[1:])))
        assert runs and set(runs)<=files.keys()
    names=["include/jet_mass_spectra.h","include/jet_event_matching.h","include/v0_candidate_categories.h","matching/build_v0_jet_ntuple.C"]
    hashes={name:digest(analysis/name) for name in names}
    assert hashes=={name:digest(snapshot/name) for name in names},"Review analysis changes before running"
    assert "constexpr int bits[] = {12, 15, 20, 21, 22, 23, 32, 33, 34};" in (analysis/names[-1]).read_text()
    code=work/"select_jet_hosts.cc"
    dest=work/"out"
    dest.mkdir(exist_ok=True)
    d=Path(tempfile.mkdtemp(prefix="jet_hosts_ana591_",dir=dest))
    print(d,flush=True)
    (d/"runs.txt").write_text("".join(f"{i}\n" for i in runs))
    paths=[f for r in runs for f in [files[r],matched/f"v0_jet_matched_{r}.root"]]
    def signature():
        return {str(f):[f.stat().st_size,f.stat().st_mtime_ns] for f in paths}
    meta=dict(input_record=source,analysis_sha256=hashes,source_sha256=digest(code),files=signature(),runs=runs)
    (d/"provenance.json").write_text(json.dumps(meta,indent=1))
    cmd="""source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null || exit 1
    g++ -O2 -I../analysis/include $(root-config --cflags) select_jet_hosts.cc -o "$1/select" $(root-config --libs) || exit 2
    exec "$1/select" "$2" "$3" "$1" "$1/runs.txt"
    """
    with (d/"process.log").open("w") as log:
        rc=subprocess.run(["bash","--norc","-c",cmd,"hosts",str(d),str(merge),str(matched)],cwd=work,stdout=log,stderr=subprocess.STDOUT).returncode
    if rc:
        print((d/"process.log").read_text(errors="replace")[-1200:])
        raise SystemExit(rc)
    assert meta['files']==signature() and meta['source_sha256']==digest(code)
    with (d/"counts.csv").open() as h:
        rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(h)]
    assert [r["run"] for r in rows]==runs
    sums={k:sum(r[k] for r in rows) for k in rows[0] if k!="run"}
    if runs==sorted(files):
        assert sums["events"]==source["jet_tree_entries"]
        assert sums["matched_rows"]==sum(source["matched_rows"].values())
    for r in rows:
        assert r["events"]>=r["gl1"]>=r["jet_pvz"]>=r["jet5"]>=r["contained"]>=r["hosts5"]>=r["hosts10"]>=r["bit12_10"]
        assert r["hosts5"]>=r["hosts_any_candidate"]>=r["hosts_os_candidate"]
    (d/"totals.json").write_text(json.dumps(sums,indent=2))
    print(len(rows),sums)

if __name__=="__main__":main()
