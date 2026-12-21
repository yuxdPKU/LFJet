#!/usr/bin/env python3
"""Queue one contiguous Run 29 segment range on the current node's schedd."""

import argparse
import os
from pathlib import Path
import re
import socket
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from run_segment import PHYSICAL_SAMPLES, RUN, STREAMS, live_code_digest

CONTROL = Path(__file__).resolve().parent
PROJECT = CONTROL.parents[1]
PRODUCTION = Path("/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal")
LISTS = {
    "g4": ("g4hits.list", "g4hits"),
    "calo": ("dst_calo_cluster.list", "nopileup/calocluster"),
    "truth": ("dst_truth_jet.list", "nopileup/jets"),
    "mbd": ("dst_mbd_epd.list", "nopileup/mbdepd"),
    "trkr": ("dst_trkr_hit.list", "nopileup/trkrhit"),
    "hittruth": ("dst_truth.list", "nopileup/trkrhit"),
}


def selected_files(sample, stream, segments):
    """Read each central list once, matching by the segment in the physical filename."""
    filename, storage = LISTS[stream]
    listing = PROJECT / "list_run29" / sample / filename
    generator = PHYSICAL_SAMPLES[sample]
    directory = PRODUCTION / storage / "run0029" / generator.removeprefix("pythia8_").lower()
    prefix = f"{STREAMS[stream]}_{generator}-{RUN:010d}-"
    pattern = re.compile(re.escape(prefix) + r"([0-9]{6})\.root")
    selected = {}
    with listing.open() as source:
        for number, line in enumerate(source, 1):
            name = line.strip()
            if not name or name.startswith("#"):
                continue
            basename = os.path.basename(name)
            match = pattern.fullmatch(basename)
            if not match or (name != basename and name != str(directory / basename)):
                raise ValueError(f"{listing}:{number}: expected {prefix}NNNNNN.root, got {name}")
            segment = int(match[1])
            if segment not in segments:
                continue
            if segment in selected:
                raise ValueError(f"{listing}:{number}: duplicate segment {segment:06d}")
            selected[segment] = directory / basename
    if len(selected) != len(segments):
        missing = next(i for i in segments if i not in selected)
        raise ValueError(f"{listing}: missing requested segment {missing:06d}")
    for index in {segments.start, segments.stop - 1, segments.start + len(segments) // 2}:
        if not selected[index].is_file() or selected[index].stat().st_size == 0:
            raise ValueError(f"missing or empty input: {selected[index]}")
    return selected


def write_items(sample, segments, path):
    files = [selected_files(sample, stream, segments) for stream in LISTS]
    with path.open("w") as rows:
        for segment in segments:
            print(segment, *(index[segment] for index in files), sep="\t", file=rows)


def check_preview(path, sample, segments):
    # Condor may share constant attributes across jobs. Args varies for every segment.
    arguments = []
    with path.open() as ads:
        for line in ads:
            if line.startswith("Args="):
                match = re.search(r"--sample (\w+) --segment (\d+) ", line)
                if not match or match[1] != sample:
                    raise ValueError(f"unexpected dry-run arguments: {line[:180]}")
                arguments.append(int(match[2]))
    if arguments != list(segments):
        raise ValueError("Condor preview does not match the requested segment range")
    print(f"Dry-run verified {len(arguments)} jobs, segments {arguments[0]:06d} to {arguments[-1]:06d}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", choices=PHYSICAL_SAMPLES)
    parser.add_argument("--first", type=int, default=0, help="first segment ID, inclusive (default 0)")
    parser.add_argument("--count", type=int, required=True, help="number of 1000-event segments")
    parser.add_argument("--output-base",type=Path,help="alternate MC campaign directory for a different code version")
    parser.add_argument("--dry-run", action="store_true", help="expand the submit file without queueing jobs")
    args = parser.parse_args()
    if not args.dry_run:
        parser.error("Use campaign.py to publish a batch after duplicate checks.")
    if args.first < 0 or args.count < 1 or args.first + args.count > 1000000:
        parser.error("select a nonempty range within 000000 to 999999")
    if args.output_base is not None and (not args.output_base.is_absolute() or
            not re.fullmatch(r"/[A-Za-z0-9_/+.-]+", str(args.output_base)) or ".." in args.output_base.parts):
        parser.error("use an absolute MC output directory without spaces or parent components")
    segments = range(args.first, args.first + args.count)
    node = socket.gethostname().split(".")[0]
    if not re.fullmatch(r"[A-Za-z0-9_-]+", node):
        parser.error("invalid submit host name")

    with tempfile.TemporaryDirectory(prefix="lfjet-submit-") as tmp:
        items = Path(tmp) / "items.tsv"
        write_items(args.sample, segments, items)
        code = live_code_digest(CONTROL / "macro")
        (CONTROL / "logs" / node).mkdir(parents=True, exist_ok=True)
        print(f"{node} {args.sample} {segments.start:06d}–{segments.stop-1:06d} "
              f"{args.count} jobs, {args.count*1000} events", flush=True)
        cmd = ["condor_submit", "-single-cluster", "-maxjobs", str(args.count),
               "-batch-name", f"LFJet-{args.sample}-{segments.start}-{segments.stop-1}"]
        if args.dry_run:
            cmd.extend(["-dry-run", str(Path(tmp) / "preview.ads")])
        else:
            cmd.append("-terse")
        description = PROJECT / "myCondor_run29.job"
        if args.output_base is not None:
            # Expand the selected path in a private job description. The original
            # job file sets outputBase explicitly and overrides a submit macro.
            body,n = re.subn(r"(?m)^outputBase[ \t]*=.*$", "outputBase = " + str(args.output_base),
                             description.read_text())
            if n != 1:
                raise ValueError("expected a single outputBase assignment in myCondor_run29.job")
            description = Path(tmp) / "run29.job"
            description.write_text(body)
        cmd.extend([f"sample={args.sample}", f"optionsFile={items}", f"submitNode={node}",
                    f"codeDigest={code}", str(description)])
        guarded = [sys.executable, str(CONTROL / "run_guarded.py"), "--timeout", "240", "--", *cmd]
        result = subprocess.run(guarded, cwd=PROJECT)
        if args.dry_run and result.returncode == 0:
            check_preview(Path(tmp) / "preview.ads", args.sample, segments)
            if args.output_base is not None and ("--output-base "+str(args.output_base)+" ") not in (Path(tmp) / "preview.ads").read_text():
                raise RuntimeError("Condor did not use the requested output base")
        return result.returncode


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError) as exc:
        print(f"Run 29 submission failed: {exc}", file=sys.stderr)
        raise SystemExit(1)
