#!/usr/bin/env python3
"""Build aligned LFJet Track and Seed input lists per matching Calo DST."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time


PRODUCTION = Path("/sphenix/lustre01/sphnxpro/production/run3pp/physics")
TRACKING_TAG = "ana591_2026p007_v001"
PAIRS_PER_JOB = 50
CALO_TAG = "pro001_pcdb001_v001"
TRACK_KIND = "DST_TRKR_TRACKS"
SEED_KIND = "DST_TRKR_SEED"
CALO_KIND = "DST_CALOFITTING"
MANAGED_NAME = re.compile(r"run3pp-\d{8}-calo-\d{5}(?:-\d{5})?\.list")
DEFAULT_TIMEOUT = 1200.0


def tracking_segments(kind):
    base = PRODUCTION / TRACKING_TAG / kind
    segments_by_run = {}
    with os.scandir(base) as runs:
        for folder in runs:
            if not folder.name.isascii() or not folder.name.isdecimal() or not folder.is_dir():
                continue
            run = int(folder.name)
            if folder.name != str(run):
                continue
            prefix = f"{kind}_run3pp_{TRACKING_TAG}-{run:08d}-"
            segment_name = re.compile(re.escape(prefix) + r"([0-9]{5})\.root")
            with os.scandir(folder.path) as files:
                segments_by_run[run] = {
                    int(match.group(1))
                    for entry in files
                    if (match := segment_name.fullmatch(entry.name)) and entry.is_file()
                }
    return segments_by_run


def calo_segments(runs):
    base = PRODUCTION / CALO_TAG / CALO_KIND
    segment_name = re.compile(rf"{CALO_KIND}_run3pp_{CALO_TAG}-([0-9]{{8}})-([0-9]{{5}})\.root")
    segments_by_run = defaultdict(set)
    for lower in sorted({run // 100 * 100 for run in runs}):
        folder = base / f"run_{lower:08d}_{lower + 100:08d}"
        if not folder.is_dir():
            continue
        with os.scandir(folder) as files:
            for entry in files:
                match = segment_name.fullmatch(entry.name)
                if match is None:
                    continue
                run, segment = map(int, match.groups())
                if run in runs and lower <= run < lower + 100 and entry.is_file():
                    segments_by_run[run].add(segment)
    return segments_by_run


def catalog_segments():
    """One read-only FileCatalog snapshot for tracks, seeds and fitted towers."""
    query = f"""
        SELECT dsttype, runnumber, string_agg(segment::text, ',')
        FROM public.datasets
        WHERE dataset = 'run3pp' AND status = 1 AND events > 0 AND size > 0
          AND ((tag = '{TRACKING_TAG}' AND dsttype IN ('{TRACK_KIND}', '{SEED_KIND}'))
            OR (tag = '{CALO_TAG}' AND dsttype = '{CALO_KIND}'))
          AND filename = dsttype || '_run3pp_' || tag || '-' ||
              lpad(runnumber::text,8,'0') || '-' || lpad(segment::text,5,'0') || '.root'
        GROUP BY dsttype, runnumber
    """
    result = subprocess.run(
        ["psql", "-X", "-qAt", "-F", "\t", "-v", "ON_ERROR_STOP=1", "-d", "FileCatalog", "-c", query],
        text=True, stdout=subprocess.PIPE, timeout=180)
    if result.returncode:
        raise RuntimeError("FileCatalog query failed.")
    valid = {kind: {} for kind in (TRACK_KIND, SEED_KIND, CALO_KIND)}
    for row in result.stdout.splitlines():
        kind, run, segments = row.split("\t")
        valid[kind][int(run)] = set(map(int, segments.split(",")))
    return valid


def discover_lists():
    valid = catalog_segments()
    tracks = tracking_segments(TRACK_KIND)
    print(f"Track DST files: {sum(map(len, tracks.values())):,}", flush=True)
    seeds = tracking_segments(SEED_KIND)
    print(f"Seed DST files: {sum(map(len, seeds.values())):,}", flush=True)
    if not tracks or not seeds:
        raise RuntimeError("The production paths did not contain Track and Seed run directories.")

    paired_runs = tracks.keys() & seeds.keys()
    calos = calo_segments(paired_runs)
    lists = {}
    unmatched_pairs = 0
    for run in sorted(paired_runs):
        groups = defaultdict(list)
        paired = tracks[run] & seeds[run]
        paired &= valid[TRACK_KIND].get(run, set()) & valid[SEED_KIND].get(run, set())
        for segment in sorted(paired):
            groups[segment // 100].append(segment)
        for calo_segment, segments in groups.items():
            if (calo_segment not in calos.get(run, ()) or
                    calo_segment not in valid[CALO_KIND].get(run, ())):
                unmatched_pairs += len(segments)
                continue
            for first in range(0, len(segments), PAIRS_PER_JOB):
                block = segments[first:first + PAIRS_PER_JOB]
                name = f"run3pp-{run:08d}-calo-{calo_segment:05d}-{block[0]:05d}.list"
                lists[Path(str(run)) / name] = (run, block)
    if not lists:
        raise RuntimeError("No Track–Seed pairs had matching Calo files.")
    pairs = sum(len(segments) for _, segments in lists.values())
    runs = len({run for run, _ in lists.values()})
    print(f"Matched: {len(lists):,} lists across {runs} runs, {pairs:,} Track–Seed pairs. "
          f"Pairs without Calo: {unmatched_pairs:,}.", flush=True)
    return lists


def list_bytes(run, segments, kind):
    if not 1 <= len(segments) <= PAIRS_PER_JOB or segments[0] // 100 != segments[-1] // 100:
        raise ValueError(f"Run {run} has an invalid Calo group size: {len(segments)}")
    prefix = f"{PRODUCTION}/{TRACKING_TAG}/{kind}/{run}/{kind}_run3pp_{TRACKING_TAG}-{run:08d}-"
    return "".join(f"{prefix}{segment:05d}.root\n" for segment in segments).encode("ascii")


def existing_lists(output):
    if output.is_symlink():
        raise RuntimeError(f"Output path is a symbolic link: {output}")
    if not output.exists():
        return {}
    if not output.is_dir():
        raise RuntimeError(f"Output path is not a directory: {output}")

    files = {}
    with os.scandir(output) as folders:
        for folder in folders:
            if not folder.name.isascii() or not folder.name.isdecimal():
                continue
            if not folder.is_dir(follow_symlinks=False):
                raise RuntimeError(f"Expected a regular run directory: {folder.path}")
            with os.scandir(folder.path) as entries:
                for entry in entries:
                    if MANAGED_NAME.fullmatch(entry.name):
                        relative = Path(folder.name) / entry.name
                        files[relative] = entry.is_file(follow_symlinks=False)
    return files


def compare(output, lists, kind):
    existing = existing_lists(output)
    missing = lists.keys() - existing.keys()
    extra = existing.keys() - lists.keys()
    changed = []
    for relative in sorted(existing.keys() & lists.keys()):
        if not existing[relative] or (output / relative).read_bytes() != list_bytes(*lists[relative], kind):
            changed.append(relative)
    for label, entries in (("Changed", changed), ("Unexpected", extra), ("Missing", missing)):
        if entries:
            print(f"{label} lists in {output}: {len(entries):,}; examples: "
                  + ", ".join(map(str, sorted(entries)[:5])), flush=True)
    return missing, bool(changed or extra)


def write_staged(stage, lists, entries, kind):
    for folder in sorted({relative.parent for relative in entries}):
        (stage / folder).mkdir()
    for relative in sorted(entries):
        with (stage / relative).open("xb") as stream:
            stream.write(list_bytes(*lists[relative], kind))


def publish_staged(output, stage, lists, entries, kind):
    if not os.path.lexists(output):
        try:
            # A fresh tree becomes visible in one rename.
            stage.rename(output)
        except OSError:
            if not output.is_dir():
                raise
        else:
            return len(entries)

    if output.is_symlink() or not output.is_dir():
        raise RuntimeError(f"Expected a regular output directory: {output}")

    for folder in sorted({relative.parent for relative in entries}):
        path = output / folder
        path.mkdir(exist_ok=True)
        if path.is_symlink() or not path.is_dir():
            raise RuntimeError(f"Expected a regular run directory: {path}")

    count = 0
    for relative in sorted(entries):
        dest = output / relative
        try:
            # Linking a complete staged file fails if that name was created concurrently.
            os.link(stage / relative, dest)
        except FileExistsError:
            if dest.is_symlink() or not dest.is_file() or dest.read_bytes() != list_bytes(*lists[relative], kind):
                raise RuntimeError(f"Conflicting list appeared during publication: {dest}") from None
        else:
            count += 1
    return count


def publish(lists, pending):
    with ExitStack() as stack:
        staged = []
        for output, kind, entries in pending:
            if not entries:
                continue
            output.parent.mkdir(parents=True, exist_ok=True)
            stage_parent = output if output.is_dir() else output.parent
            stage = Path(stack.enter_context(tempfile.TemporaryDirectory(
                prefix=f".{output.name}.staging-", dir=stage_parent)))
            write_staged(stage, lists, entries, kind)
            stage.chmod(0o755)
            staged.append((output, stage, entries, kind))
        # Finish both split trees before publishing either of them.
        return {
            output: publish_staged(output, stage, lists, entries, kind)
            for output, stage, entries, kind in staged
        }


def worker(output, check):
    lists = discover_lists()
    outputs = [(output / "track_list_run3pp_ana591", TRACK_KIND),
               (output / "seed_list_run3pp_ana591", SEED_KIND)]

    pending = []
    has_conflicts = False
    for directory, kind in outputs:
        missing, conflicts = compare(directory, lists, kind)
        pending.append((directory, kind, missing))
        has_conflicts |= conflicts
    has_missing = any(missing for _, _, missing in pending)

    if check:
        if has_missing or has_conflicts:
            return 1
    elif has_conflicts:
        raise RuntimeError("Existing lists conflict with this inventory. Use --output with a new directory.")

    created = {}
    if has_missing:
        created = publish(lists, pending)
        for directory, kind in outputs:
            missing, conflicts = compare(directory, lists, kind)
            if missing or conflicts:
                raise RuntimeError(f"The output did not match the inventory after publication: {directory}")

    for directory, _ in outputs:
        status = "" if check else f"; wrote {created.get(directory, 0):,} new lists"
        print(f"Verified {len(lists):,} lists in {directory}{status}.", flush=True)
    return 0


def interrupt(signum, frame):
    raise KeyboardInterrupt


def group_exists(pgid):
    try:
        os.killpg(pgid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        groups = subprocess.run(["ps", "-axo", "pgid="], capture_output=True, text=True,
                                check=True, timeout=2)
        return str(pgid) in groups.stdout.split()
    return True


def stop_group(child):
    for sig, grace in ((signal.SIGTERM, 10), (signal.SIGKILL, 2)):
        if not group_exists(child.pid):
            return
        try:
            os.killpg(child.pid, sig)
        except ProcessLookupError:
            return
        except PermissionError as exc:
            if group_exists(child.pid):
                raise RuntimeError(f"Could not terminate process group {child.pid}.") from exc
            return
        deadline = time.monotonic() + grace
        while group_exists(child.pid) and time.monotonic() < deadline:
            child.poll()
            time.sleep(0.05)
    if group_exists(child.pid):
        raise RuntimeError(f"Could not verify cleanup of process group {child.pid}.")


def run_guarded(output, check, timeout):
    command = [sys.executable, str(Path(__file__).resolve()), "--worker", "--output", str(output)]
    if check:
        command.append("--check")
    child = subprocess.Popen(command, start_new_session=True)
    try:
        return child.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        print(f"DST list processing exceeded {timeout:g} seconds.", file=sys.stderr, flush=True)
        return 124
    except KeyboardInterrupt:
        return 130
    finally:
        # A second interrupt must not interrupt process-group cleanup.
        for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
            signal.signal(sig, signal.SIG_IGN)
        stop_group(child)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="compare existing lists with the current inventory without writing")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent,
                        help="project root for paired Run 3 p+p ana591 lists (default: this script's directory)")
    parser.add_argument("--timeout", type=float, default=DEFAULT_TIMEOUT,
                        help=f"total time limit in seconds (default: {DEFAULT_TIMEOUT:g})")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("--timeout must be a finite positive number")

    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, interrupt)

    try:
        output = args.output.resolve()
        if args.worker:
            return worker(output, args.check)
        return run_guarded(output, args.check, args.timeout)
    except KeyboardInterrupt:
        return 130
    except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
        print(exc, file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    sys.exit(main())
