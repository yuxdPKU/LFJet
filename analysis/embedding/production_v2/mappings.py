"""Read-only track20 input resolution for run3pp ana.591 and CDB 2026p007.

Input segment must be verified against the original DST header. The event
number divided by 1000 is only a hint. Map windows are inclusive on both ends.
"""
from functools import lru_cache
import math
from pathlib import Path
import re

SHARED = Path('/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared')
RAW = Path('/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001/DST_COMBINED')
TAG = '2026p007'


def _required(path):
    if not path.is_file() or not path.stat().st_size:
        raise FileNotFoundError(f'Missing or empty input: {path}')
    return str(path)


def _lines(path):
    with path.open() as stream:
        for line in stream:
            fields = line.partition('#')[0].split()
            if fields:
                yield fields


@lru_cache(maxsize=None)
def _values(path, cast):
    data = {}
    for row in _lines(path):
        run = int(row[0])
        if run in data:
            raise ValueError(f'Duplicate run {run} in {path}')
        data[run] = cast(row[1])
    return data


def _align(tables, name, run):
    path = tables / f'{name}_{run}_{TAG}.txt'
    if not path.exists() or not path.stat().st_size:
        path = tables / f'{name}_79516_{TAG}.txt'
    return _required(path)


@lru_cache(maxsize=128)
def _conditions(shared, run):
    tables = shared / 'tables'
    si = _align(tables, 'shift_table', run)
    tpc = _align(tables, 'tpc_shift_table', run)
    shift = _values(tables / f'tpcshift_{TAG}.txt', int)[run]
    vdrift = _values(tables / f'vdrift_{TAG}.txt', float)[run]
    if not (math.isfinite(vdrift) and vdrift > 0):
        raise ValueError(f'Invalid drift velocity for {run}')
    dead = shared / 'masks' / f'tpcdead_{run}.txt'
    _required(dead)
    pads = set()
    for row in _lines(dead):
        layer, side, sector, pad = map(int, row)
        if min(layer, side, sector, pad) < 0 or side > 1 or sector > 11 or pad >= 65536:
            raise ValueError(f'Invalid TPC pad at {dead}: {row}')
        pads.add((layer, side, sector, pad))
    if not pads:
        raise ValueError(f'No dead pads in {dead}')
    maps = shared / 'maps'
    ranges = []
    index = maps / f'fwd{run}_{TAG}_segmap.txt'
    if index.is_file():
        for first, last, key in _lines(index):
            lo, hi = int(first), int(last)
            if not (0 <= lo <= hi and re.fullmatch(fr'fwd{run}_static_{TAG}_k[0-9]+', key)):
                raise ValueError(f'Invalid segment entry in {index}')
            ranges.append((lo, hi, _required(maps / (key + '.root'))))
    else:
        ranges.append((0, 99999, _required(maps / f'fwd{run}_static_{TAG}.root')))
    return dict(dead=str(dead), si=si, tpc=tpc, shift=shift, vdrift=vdrift, pads=len(pads)), tuple(ranges)


def raw_path(run, segment):
    """Prefer the grouped layout. Three late additions use per-run folders."""
    run, segment = int(run), int(segment)
    if not (0 < run <= 99999999 and 0 <= segment <= 99999):
        raise ValueError((run, segment))
    lo = run // 100 * 100
    filename = f'DST_COMBINED_run3pp_ana581_2026p005_v001-{run:08d}-{segment:05d}.root'
    grouped = RAW / f'run_{lo:08d}_{lo + 100:08d}' / filename
    return grouped if grouped.is_file() else RAW / str(run) / filename


def resolve(run: int, segment: int) -> dict:
    """Return paths, EMBTPCSHIFT, drift speed in cm/ns and unique pad count."""
    run, segment = int(run), int(segment)
    values, ranges = _conditions(SHARED, run)
    assigned = [path for lo, hi, path in ranges if lo <= segment <= hi]
    if len(assigned) != 1:
        raise ValueError(f'Run {run}, segment {segment}: expected exactly one forward map, found {len(assigned)}')
    return dict(values, raw=_required(raw_path(run, segment)), map=assigned[0])
