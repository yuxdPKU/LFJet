#!/usr/bin/env python3
"""Run and publish one aligned Run 29 MC segment."""

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time


STREAMS = {
    "g4": "G4Hits",
    "calo": "DST_CALO_CLUSTER",
    "truth": "DST_TRUTH_JET",
    "mbd": "DST_MBD_EPD",
    "trkr": "DST_TRKR_HIT",
    "hittruth": "DST_TRUTH",
}
KFP_CHANNELS = ("pipi_reco", "ppi_reco", "pipi_likesign_reco", "ppi_likesign_reco")
PHYSICAL_SAMPLES = {
    "MB": "pythia8_Detroit",
    "Jet10GeV": "pythia8_Jet10",
    "Jet12GeV": "pythia8_Jet12",
    "Jet20GeV": "pythia8_Jet20",
}
INSTALL = Path("/sphenix/u/xyu3/install")
MC_MACROS = ("Fun4All_LF_jet_sim_run29.C", "KFParticle_selections.C")
LFJET_LIBRARIES = ("libLFJetReco.so", "libLFJetMCWriters.so", "libLFJetVertexSelection.so")
LFJET_HEADERS = (
    "LFJetVertexSelection.h", "caloTreeGen.h", "JESMCTreeGen.h", "LFJetMCEventKey.h",
    "LFJetMCTruthWriter.h", "LFJetMCTrackMatchWriter.h",
)
RUN = 29
UNMATCHED_TRACK_ID = (1 << 32) - 1
INVALID_CROSSING = (1 << 15) - 1
SETUP = """
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null || exit $?
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null || exit $?
"""
FUN4ALL_REPORT = re.compile(
    r"^Grouped DST events processed:\s*(\d+)\s*\(Fun4All run status\s*(-?\d+)\)\s*$"
)
stop_signal = None


class CleanupError(RuntimeError):
    pass


class WorkerInterrupted(RuntimeError):
    pass


def request_stop(signum, _frame):
    global stop_signal
    stop_signal = signum


def check_running(deadline):
    if stop_signal is not None:
        raise WorkerInterrupted(f"received signal {stop_signal}")
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise TimeoutError("segment exceeded its wall-clock timeout")
    return remaining


def group_exists(process):
    process.poll()
    try:
        os.killpg(process.pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError as error:
        raise CleanupError(f"cannot check owned process group {process.pid}") from error


def finish_group(process):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        if not group_exists(process):
            return
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            process.poll()
            return
        except OSError as error:
            raise CleanupError(f"cannot kill owned process group {process.pid}: {error}") from error
        cleanup_deadline = time.monotonic() + 3
        while group_exists(process) and time.monotonic() < cleanup_deadline:
            time.sleep(0.05)
    if group_exists(process):
        raise CleanupError(f"cleanup verification failed for process group {process.pid}")


def run_guarded(script, args, cwd, deadline):
    check_running(deadline)
    process = subprocess.Popen(
        ["bash", "-c", SETUP + script, "lf-jet-mc", *map(str, args)],
        cwd=cwd,
        start_new_session=True,
    )
    try:
        while True:
            try:
                rc = process.wait(timeout=min(1.0, check_running(deadline)))
                break
            except subprocess.TimeoutExpired:
                continue
    finally:
        finish_group(process)
    check_running(deadline)
    if rc != 0:
        raise RuntimeError(f"subprocess exited with status {rc}")


def output_file(output, channel, segment):
    return output / channel / f"outputKFParticle_{channel}_{RUN:08d}_{segment:05d}_00000.root"


def verify_output(output, result_path, sample, segment, expected_events):
    import ROOT

    if sample not in PHYSICAL_SAMPLES.values():
        raise ValueError(f"unknown physical sample: {sample}")
    if not 0 <= segment <= 999999 or expected_events <= 0:
        raise ValueError("invalid verification segment or event count")

    ROOT.gROOT.SetBatch(True)
    handles = []
    summary = {}
    event_branches = ("run", "segment", "event")
    required_channels = ("mctruth", "mc_track_match", "jet_reco", "vertex_qa")
    expected_paths = {output_file(output, name, segment) for name in (*required_channels, *KFP_CHANNELS)}
    actual_paths = {path for path in output.rglob("*.root") if path.is_file() or path.is_symlink()}
    leftovers = actual_paths - expected_paths
    if leftovers:
        raise RuntimeError(f"unexpected or unpublished output files: {sorted(leftovers)}")

    def open_file(channel, optional=False):
        path = output_file(output, channel, segment)
        if optional and not path.exists():
            return None
        if not path.is_file() or path.is_symlink():
            raise RuntimeError(f"missing or invalid output: {path}")
        handle = ROOT.TFile.Open(str(path), "READ")
        if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"unreadable or recovered ROOT file: {path}")
        handles.append(handle)
        return handle

    def tree(handle, name, branches, label=None):
        obj = handle.Get(name)
        if not obj or not obj.InheritsFrom("TTree"):
            raise RuntimeError(f"missing tree {name} in {handle.GetName()}")
        missing = [field for field in branches if not obj.GetBranch(field)]
        if missing:
            raise RuntimeError(f"missing branches in {name}: {missing}")
        if branches[:3] == event_branches and (obj.GetBranch("sample") or obj.GetBranch("source_file")):
            raise RuntimeError(f"unexpected legacy event-key branches in {name}")
        obj.SetBranchStatus("*", 0)
        for branch in branches:
            obj.SetBranchStatus(branch, 1)
        summary[label or name] = int(obj.GetEntries())
        return obj

    def event_id(row):
        event = int(row.event)
        if int(row.run) != RUN or int(row.segment) != segment or event < 0:
            raise RuntimeError(f"unexpected event identity: {sample}:{row.run}:{row.segment}:{event}")
        return event

    try:
        truth = open_file("mctruth")
        truth_ids = set()
        truth_jet_fields = tuple(f"truth_jet_r04_{field}" for field in ("id", "e", "pt", "eta", "phi"))
        for row in tree(truth, "truth_jet", (*event_branches, "truth_jet_r04_present", *truth_jet_fields)):
            key = event_id(row)
            if key in truth_ids or not bool(row.truth_jet_r04_present):
                raise RuntimeError(f"duplicate truth event or missing R04 truth jets: {key}")
            if len({len(getattr(row, field)) for field in truth_jet_fields}) != 1:
                raise RuntimeError(f"inconsistent R04 truth jet vector sizes in event {key}")
            truth_ids.add(key)
        if len(truth_ids) != expected_events:
            raise RuntimeError(f"expected {expected_events} truth events, found {len(truth_ids)}")

        truth_daughters = defaultdict(set)
        seen_mothers = set()
        daughter_fields = tuple("g4_daughter_" + field for field in ("ids", "pdgs", "px", "py", "pz", "e"))
        v0_fields = (*event_branches, "g4_mother_id", "g4_mother_pdg", "xi_origin", "g4_target_decay",
                     *daughter_fields)
        for row in tree(truth, "truth_v0", v0_fields):
            key = event_id(row)
            mother = (key, int(row.g4_mother_id))
            daughters = {int(daughter) for daughter in row.g4_daughter_ids}
            if (key not in truth_ids or mother in seen_mothers or int(row.g4_mother_pdg) not in (310, -3122, 3122)
                    or not row.g4_target_decay or len(daughters) != 2
                    or any(len(getattr(row, field)) != 2 for field in daughter_fields)):
                raise RuntimeError(f"invalid G4 truth V0 row in event {key}")
            seen_mothers.add(mother)
            truth_daughters[key].update(daughters)

        for name, field in (("hepmc_v0", "pdg"), ("decay_finder", "decay_pdgs")):
            for row in tree(truth, name, (*event_branches, field)):
                if event_id(row) not in truth_ids:
                    raise RuntimeError(f"orphan {name} row")

        jets_file = open_file("jet_reco")
        jet_events = set()
        reco_jet_fields = tuple(f"unsubjet04_{field}" for field in
                               ("e", "et", "pt", "eta", "phi", "pt_calib",
                                "emcal_frac", "ihcal_frac", "ohcal_frac"))
        for row in tree(jets_file, "jettree", ("run_id", "event_id", *reco_jet_fields), "jet_events"):
            key = int(row.event_id)
            if int(row.run_id) != RUN or key not in truth_ids or key in jet_events:
                raise RuntimeError(f"duplicate or orphan jet event: {row.run_id}:{key}")
            if len({len(getattr(row, field)) for field in reco_jet_fields}) != 1:
                raise RuntimeError(f"inconsistent R04 reco jet vector sizes in event {key}")
            jet_events.add(key)

        matched = Counter()
        seen_edges = set()
        unmatched = set()
        match_file = open_file("mc_track_match")
        match_fields = (*event_branches, "truth_track_id", "reco_track_id", "has_reco_match",
                        "match_weight", "bunch_crossing", "bunch_crossing_valid", "nMVTX", "nINTT")
        for row in tree(match_file, "TrackTruthMatches", match_fields):
            event = event_id(row)
            truth_track = int(row.truth_track_id)
            key = (event, truth_track)
            if truth_track not in truth_daughters.get(event, ()):
                raise RuntimeError(f"track match references foreign truth daughter: {key}")
            reco_track = int(row.reco_track_id)
            weight = float(row.match_weight)
            crossing = int(row.bunch_crossing)
            if bool(row.has_reco_match):
                if (key in unmatched or not 0 <= reco_track < UNMATCHED_TRACK_ID or not math.isfinite(weight)
                        or weight < 0 or bool(row.bunch_crossing_valid) != (crossing != INVALID_CROSSING)):
                    raise RuntimeError(f"invalid reco match for truth daughter {key}")
                if (key, reco_track) in seen_edges:
                    raise RuntimeError(f"duplicate track match: {key} to {reco_track}")
                seen_edges.add((key, reco_track))
                matched[key] += int(weight > 0)
            else:
                if (key in matched or key in unmatched or reco_track != UNMATCHED_TRACK_ID or weight != 0
                        or crossing != INVALID_CROSSING or bool(row.bunch_crossing_valid)
                        or int(row.nMVTX) != 0 or int(row.nINTT) != 0):
                    raise RuntimeError(f"invalid unmatched row for truth daughter {key}")
                unmatched.add(key)

        downstream = {(event, daughter) for event in jet_events for daughter in truth_daughters.get(event, ())}
        missing_links = downstream - matched.keys() - unmatched
        if missing_links:
            raise RuntimeError(f"{len(missing_links)} truth daughters in jet events lack match rows")
        downstream_matches = sum(matched[key] > 0 for key in downstream)
        if not jet_events:
            raise RuntimeError("no downstream event entries in jettree")
        summary["jet_event_coverage"] = len(jet_events) / expected_events
        summary["jet_event_truth_daughters"] = len(downstream)
        summary["jet_event_matched_truth_daughters"] = downstream_matches

        qa = tree(open_file("vertex_qa"), "VertexQA", ("passed", "selected_svtx_z", "mode"), "vertex_qa")
        n_pass = 0
        for vertex in qa:
            if int(vertex.mode) != 3:
                raise RuntimeError("unexpected vertex mode")
            if vertex.passed:
                n_pass += 1
                if not abs(vertex.selected_svtx_z) < 10:
                    raise RuntimeError("invalid selected SVTX")
        if n_pass != len(jet_events):
            raise RuntimeError("inconsistent Jet and VertexQA event counts")
        for channel in KFP_CHANNELS:
            candidates_file = open_file(channel, optional=True)
            if not candidates_file:
                summary[channel] = 0
                continue
            for row in tree(candidates_file, "DecayTree",
                            ("runNumber", "eventNumber", "track_1_track_ID", "track_2_track_ID"), channel):
                if int(row.runNumber) != RUN or int(row.eventNumber) not in jet_events:
                    raise RuntimeError(f"KFParticle candidate is missing its jet event in {channel}")
    finally:
        for handle in handles:
            handle.Close()

    result_path.write_text(json.dumps(summary, sort_keys=True) + "\n")
    print(f"Jet event coverage: {len(jet_events)}/{expected_events} for {sample} segment {segment:06d}", flush=True)
    print(f"Validated output entries: {json.dumps(summary, sort_keys=True)}", flush=True)


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def live_code_identity(macro_dir):
    # A shared directory can have a different mount prefix on an execute host.
    files = {f"macro/{name}": macro_dir / name for name in MC_MACROS}
    files.update({f"lib/{name}": INSTALL / "lib" / name for name in LFJET_LIBRARIES})
    files.update({f"include/lfjet/{name}": INSTALL / "include" / "lfjet" / name for name in LFJET_HEADERS})
    return {label: digest(path) for label, path in files.items()}


def code_digest(checksums):
    encoded = json.dumps(checksums, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def live_code_digest(macro_dir):
    return code_digest(live_code_identity(Path(macro_dir)))


def campaign_identity(args):
    physical_sample = PHYSICAL_SAMPLES.get(args.sample)
    if physical_sample is None:
        raise ValueError(f"unknown Run 29 sample: {args.sample}")
    if not 0 <= args.segment <= 999999 or args.events <= 0 or args.timeout <= 0:
        raise ValueError("invalid segment, event count or timeout")
    if not args.macro_dir.is_absolute() or not args.output_base.is_absolute():
        raise ValueError("macro and output directories must be absolute")
    if not re.fullmatch(r"/[A-Za-z0-9_/+.-]+", str(args.output_base)):
        raise ValueError("output directory has characters unsafe for the reconstruction macro")

    inputs = {}
    for name, stem in STREAMS.items():
        path = getattr(args, name)
        expected_name = f"{stem}_{physical_sample}-{RUN:010d}-{args.segment:06d}.root"
        if (not path.is_absolute() or "\n" in str(path) or "\r" in str(path)
                or path.name != expected_name or not path.is_file()):
            raise ValueError(f"invalid {name} input for {args.sample} segment {args.segment}: {path}")
        inputs[name] = str(path)
    macro_dir = args.macro_dir
    checksums = live_code_identity(macro_dir)
    combined = code_digest(checksums)
    if combined != args.expected_code:
        raise RuntimeError(f"live LFJet code differs from the submitted checksum: {combined}")
    return {
        "schema_version": 2,
        "run": RUN,
        "sample": args.sample,
        "physical_sample": physical_sample,
        "segment": args.segment,
        "events": args.events,
        "macro_dir": str(macro_dir),
        "code_sha256": checksums,
        "code_digest": combined,
        "inputs": inputs,
    }


CHANNELS = ("vertex_qa", "jet_reco", "mctruth", "mc_track_match", *KFP_CHANNELS)


def safe_dir(path):
    path.mkdir(exist_ok=True)
    if path.is_symlink() or not path.is_dir():
        raise RuntimeError(f"unsafe output directory: {path}")


def marker_for(sample, segment):
    return sample / "manifests" / f"{segment:06d}.json"


def frozen_record(path, segment):
    """Find a published segment in an immutable, ordered JSONL index."""
    if path.is_symlink() or path.parent.is_symlink() or not path.is_file():
        raise RuntimeError(f"invalid sample index: {path}")
    with path.open("rb") as source:
        lo, hi = 0, os.fstat(source.fileno()).st_size
        while lo < hi:
            mid = (lo + hi) // 2
            source.seek(mid)
            if mid != lo:
                source.readline()
            start = source.tell()
            if start >= hi:
                start = lo
                source.seek(start)
            row = json.loads(source.readline())
            current = row["segment"]
            if current == segment:
                return row
            if current < segment:
                lo = source.tell()
            else:
                hi = start
    # Do not accidentally start a new production in a sealed sample.
    raise RuntimeError(f"segment {segment} not found in frozen {path}, use a separate output base")


def already_complete(sample, identity):
    """Read a single commit record. Never scan files belonging to another job."""
    segment = identity["segment"]
    path = marker_for(sample, segment)
    legacy = sample / f"{segment:06d}"
    base = sample
    m = None
    if os.path.lexists(legacy):
        if os.path.lexists(path) or legacy.is_symlink():
            raise RuntimeError(f"mixed output layouts for segment {segment}")
        path = legacy / "_SUCCESS.json"
        base = legacy
    elif not os.path.lexists(path):
        path = sample / "merge" / "segments.jsonl"
        if not os.path.lexists(path):
            return False
        m = frozen_record(path, segment)
    if m is None:
        if not path.is_file() or path.is_symlink() or path.parent.is_symlink():
            raise RuntimeError(f"invalid completion record: {path}")
        m = json.loads(path.read_text())
    if not isinstance(m, dict) or any(m.get(k) != v for k, v in identity.items()):
        raise RuntimeError(f"input or production version differs from {path} (use a separate output base)")
    files = m.get("files")
    if not isinstance(files, dict):
        raise RuntimeError(f"missing file inventory in {path}")
    expected = {str(output_file(Path(), ch, segment)): ch for ch in CHANNELS}
    if not set(files) <= set(expected):
        raise RuntimeError(f"unexpected file in {path}")
    for name, ch in expected.items():
        f = base / name
        if f.parent.is_symlink() or f.is_symlink():
            raise RuntimeError(f"invalid path: {f}")
        if name in files:
            if not f.is_file() or f.stat().st_size != files[name] or files[name] <= 0:
                raise RuntimeError(f"incomplete output: {f}")
        elif ch not in KFP_CHANNELS or m["output_entries"].get(ch) != 0 or os.path.lexists(f):
            raise RuntimeError(f"unaccounted channel {ch} in {path}")
    print(f"Previously validated segment: {path}", flush=True)
    return True


def publish(sample, stage, completed, deadline):
    """Place verified ROOT files in shared channel directories and commit the manifest last."""
    segment = completed["segment"]
    commit = marker_for(sample, segment)
    safe_dir(commit.parent)
    for ch in CHANNELS:
        safe_dir(sample / ch)
        safe_dir(sample / ch / "inReconstruction")
    # mkdir is exclusive even across submit hosts. A stale lock is never stolen.
    token = commit.with_suffix(".publishing")
    token.mkdir()
    tmp = []
    linked = []
    try:
        if already_complete(sample, {k: completed[k] for k in ("sample","run","segment","events","inputs","code_digest","schema_version","physical_sample","code_sha256","macro_dir")}):
            return
        if os.path.lexists(sample / ".relayout_in_progress"):
            raise RuntimeError(f"sample is being reorganized: {sample}")
        wanted = {str(output_file(Path(), ch, segment)): ch for ch in CHANNELS}
        files = completed["files"]
        if not files or not set(files) <= set(wanted):
            raise RuntimeError("unexpected verification inventory")
        for rel, ch in wanted.items():
            if os.path.lexists(sample / rel):
                raise FileExistsError(f"uncommitted or conflicting output: {sample / rel}")
            if rel not in files and (ch not in KFP_CHANNELS or completed["output_entries"].get(ch) != 0):
                raise RuntimeError(f"missing output for {ch}")
        for rel, length in files.items():
            check_running(deadline)
            f = sample / rel
            # A private working name prevents simultaneous segments or retries from colliding.
            with tempfile.NamedTemporaryFile(prefix=f".{f.name}.", suffix=".partial",
                                             dir=f.parent / "inReconstruction", delete=False) as out:
                x = Path(out.name)
                tmp.append((x, f))
                with (stage / rel).open("rb") as src:
                    shutil.copyfileobj(src, out, 1024 * 1024)
                out.flush()
                os.fsync(out.fileno())
            shutil.copymode(stage / rel, x)
            if length <= 0 or x.stat().st_size != length or digest(x) != digest(stage / rel):
                raise RuntimeError(f"staging verification failed: {x}")
        with tempfile.NamedTemporaryFile(prefix=f".{commit.stem}.",suffix=".partial",
                                         dir=commit.parent,mode="w",delete=False) as marker:
            tmp.append((Path(marker.name),commit))
            json.dump(completed,marker,indent=2,sort_keys=True)
            marker.write("\n")
            marker.flush()
            os.fsync(marker.fileno())
        os.chmod(tmp[-1][0],0o644)
        for x,f in tmp:
            check_running(deadline)
            os.link(x,f,follow_symlinks=False)
            linked.append((x,f))
    except BaseException:
        # Remove only names created by this attempt, only before its commit.
        if not os.path.lexists(commit):
            for x,f in reversed(linked):
                if f.exists() and not f.is_symlink() and os.path.samefile(x,f):
                    f.unlink()
        raise
    finally:
        for x,_ in tmp:
            x.unlink(missing_ok=True)
        token.rmdir()
    print(f"Published validated segment: {commit}",flush=True)


def run_segment(args, deadline):
    identity = campaign_identity(args)
    args.output_base.mkdir(parents=True, exist_ok=True)
    sample = args.output_base / args.sample
    safe_dir(sample)
    if os.path.lexists(sample / ".relayout_in_progress"):
        raise RuntimeError(f"sample is being reorganized: {sample}")
    if already_complete(sample, identity):
        return
    check_running(deadline)
    scratch = Path(tempfile.mkdtemp(prefix="lfjet-mc-", dir=os.environ.get("_CONDOR_SCRATCH_DIR"))).resolve()
    pending = None
    cleanup_safe = True
    try:
        check_running(deadline)
        # The ROOT macro creates per-channel inReconstruction files privately.
        # Publish to the shared directories only after all validation succeeds.
        pending = scratch / "output"
        pending.mkdir()
        lists = []
        for key, source in identity["inputs"].items():
            path = scratch / f"{key}.list"
            path.write_text(source + "\n")
            lists.append(str(path))
        params = [str(args.events), *(json.dumps(name) for name in lists), json.dumps(str(pending) + "/"), "0"]
        macro = Path(identity["macro_dir"]) / MC_MACROS[0]
        invocation = f"{macro}({','.join(params)})"
        log_path = scratch / "fun4all.log"
        print(f"Starting {args.sample} segment {args.segment:06d} ({args.events} events), output {pending}", flush=True)
        run_guarded(
            'set -o pipefail\nroot -n -l -b -q "$1" 2>&1 | tee "$2"\n',
            (invocation, log_path),
            scratch,
            deadline,
        )
        with log_path.open(errors="replace") as log_file:
            reports = [
                tuple(map(int, match.groups()))
                for line in log_file
                if (match := FUN4ALL_REPORT.fullmatch(line.rstrip()))
            ]
        if reports != [(args.events, 0)]:
            raise RuntimeError(f"Fun4All event count or run status failed: {reports}")

        check_path = scratch / "verification.json"
        run_guarded(
            'exec python3 -u "$@"\n',
            (Path(__file__).resolve(), "--verify", pending, check_path,
             identity["physical_sample"], args.segment, args.events),
            scratch,
            deadline,
        )
        if live_code_identity(macro.parent) != identity["code_sha256"]:
            raise RuntimeError("live macros or installed LFJet files changed during processing")
        completed = {
            **identity,
            "output_entries": json.loads(check_path.read_text()),
            "files": {
                str(path.relative_to(pending)): path.stat().st_size
                for path in sorted(pending.rglob("*.root"))
            },
            "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        }
        check_running(deadline)
        publish(sample, pending, completed, deadline)
    except CleanupError:
        cleanup_safe = False
        print(f"Retaining worker paths for process-group inspection: {scratch}, {pending}", file=sys.stderr)
        raise
    finally:
        if cleanup_safe:
            shutil.rmtree(scratch)


def main():
    if sys.argv[1:2] == ["--verify"]:
        _, output, result, sample, segment, expected_events = sys.argv[1:]
        verify_output(Path(output), Path(result), sample, int(segment), int(expected_events))
        return 0

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--macro-dir", type=Path, required=True)
    parser.add_argument("--expected-code", required=True, help="SHA-256 from live_code_digest() at submission")
    parser.add_argument("--output-base", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--segment", type=int, required=True)
    for key in STREAMS:
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--events", type=int, default=1000)
    parser.add_argument("--timeout", type=int, default=36000)
    args = parser.parse_args()
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, request_stop)
    try:
        run_segment(args, time.monotonic() + args.timeout)
        return 0
    except WorkerInterrupted as error:
        print(f"Segment interrupted: {error}", file=sys.stderr)
        return 128 + stop_signal
    except TimeoutError as error:
        print(f"Segment timed out: {error}", file=sys.stderr)
        return 124
    except (RuntimeError, OSError, ValueError) as error:
        print(f"Segment failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
