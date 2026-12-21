"""Run 28 source records for the controlled tracking replays."""
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import shutil

BASE = Path("/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28")
DIGEST = "6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e"
PRODUCTION_MACRO = Path(__file__).resolve().parent / "config_check/original.C"


@lru_cache(maxsize=5)
def _index_offsets(path, size, mtime_ns):
    """Cache offsets for one immutable sample, without holding all JSON records."""
    offsets = [0]
    with path.open("rb") as stream:
        for line in stream:
            offsets.append(offsets[-1]+len(line))
    if offsets[-1] != size:
        raise ValueError(f"Changed segment index {path}")
    return offsets


def segment_record(sample_dir, segment):
    """Validate the original production identity before using a segment."""
    nested = sample_dir / f"{segment:06d}" / "_SUCCESS.json"
    flat = sample_dir / "manifests" / f"{segment:06d}.json"
    found = [p for p in (flat, nested) if os.path.lexists(p)]
    if len(found) > 1:
        raise ValueError(f"Expected one production record for {sample_dir.name}/{segment:06d}, found {found}")
    marker = found[0] if found else sample_dir / "merge/segments.jsonl"
    if marker.is_symlink() or marker.parent.is_symlink() or not marker.is_file():
        raise ValueError(f"Invalid production record {marker}")
    if found:
        record = json.loads(marker.read_text())
    else:
        stat = marker.stat()
        offsets = _index_offsets(marker, stat.st_size, stat.st_mtime_ns)
        if not 0 <= segment < len(offsets)-1:
            raise ValueError(f"Missing segment {segment} in {marker}")
        with marker.open("rb") as stream:
            stream.seek(offsets[segment])
            record = json.loads(stream.read(offsets[segment+1]-offsets[segment]))
    if (record["schema_version"], record["sample"], record["run"], record["segment"], record["events"]) != (
        2, sample_dir.name, 28, segment, 1000
    ):
        raise ValueError(f"Unexpected Run 28 identity in {marker}")
    source = json.dumps(record["code_sha256"], sort_keys=True, separators=(",", ":")).encode()
    if record["code_digest"] != DIGEST or hashlib.sha256(source).hexdigest() != DIGEST:
        raise ValueError(f"Unexpected production digest in {marker}")
    return marker, record


def frozen_reader_input(sample_dir, segment, scratch):
    """Give the frozen reader a private one-segment view, preserving its binary and headers."""
    marker, record = segment_record(sample_dir, segment)
    if marker.name == "_SUCCESS.json":
        return marker.parent
    directory = scratch / f"{segment:06d}"
    directory.mkdir()
    for channel in ("mctruth", "mc_track_match", "jet_reco", "pipi_reco", "ppi_reco"):
        name = f"{channel}/outputKFParticle_{channel}_00000028_{segment:05d}_00000.root"
        path = sample_dir / name
        size = record["files"].get(name)
        if size is None and channel in ("pipi_reco", "ppi_reco") and not os.path.lexists(path):
            continue
        if (path.parent.is_symlink() or path.is_symlink() or not path.is_file() or
                not size or path.stat().st_size != size):
            raise ValueError(f"Missing or inconsistent segment product {path}")
        (directory / channel).mkdir()
        shutil.copyfile(path, directory / name)
    return directory
