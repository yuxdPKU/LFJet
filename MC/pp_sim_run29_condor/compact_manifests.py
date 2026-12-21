#!/usr/bin/env python3
"""Check one full Run 29 merge. --apply publishes its index and removes only identical JSON copies.

Run with python3 run_guarded.py --timeout 840 -- python3 compact_manifests.py MB [--apply]
If interrupted after publication, repeat the same command to verify and remove remaining duplicates.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys
import time

sys.dont_write_bytecode = True
import run_segment as runner

CONTROL = Path('/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor')
DATA = Path('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29')
TAG = 'full_40000'
COUNT = 10000


def require(ok, label):
    if not ok:
        raise RuntimeError(str(label))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, separators=(',', ':'), sort_keys=True, allow_nan=False).encode()


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate JSON field')
    return result


def metadata(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and info.st_size > 0, path)
    return info


def checked_index(sample, folder, proof):
    config = json.loads((CONTROL / 'code.json').read_bytes())
    require(proof['tag'] == TAG and proof['sample'] == sample and
            proof['code'] == config['code_digest'], 'wrong production')
    require(set(proof['root']) == {f'all_{ch}_29.root' for ch in runner.CHANNELS},
            'incomplete merge')
    for name, expected in proof['root'].items():
        info = metadata(folder / name)
        require([info.st_size, info.st_mtime_ns] == expected, name)

    index = folder / 'segments.jsonl'
    metadata(index)
    data = index.read_bytes()
    require(sha(data) == proof['sha256'], f'bad digest {index}')
    rows = data.splitlines()
    require(len(rows) == COUNT, 'incomplete segment index')
    digests = json.loads((CONTROL / 'lists.sha256.json').read_bytes())
    for start in (0, 5000):
        table = CONTROL / 'inputs' / f'{sample}_{start:06d}.tsv'
        inputs = table.read_bytes()
        require(sha(inputs) == digests[table.name], table)
        lines = inputs.decode().splitlines()
        require(len(lines) == 5000, table)
        for i, line in enumerate(lines, start):
            cols = line.split()
            obj = json.loads(rows[i], object_pairs_hook=unique)
            require(len(cols) == len(runner.STREAMS) + 1 and
                    int(cols[0]) == i == obj['segment'] and
                    obj['inputs'] == dict(zip(runner.STREAMS, cols[1:])) and
                    obj['sample'] == sample and obj['physical_sample'] == runner.PHYSICAL_SAMPLES[sample] and
                    obj['run'] == 29 and obj['schema_version'] == 2 and
                    obj['events'] == obj['output_entries']['truth_jet'] == 1000 and
                    obj['code_digest'] == proof['code'] and obj['code_sha256'] == config['code_sha256'],
                    f'identity mismatch for {sample} segment {i}')
            rows[i] = canonical(obj)
    return rows


def signature(info):
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns,
            info.st_mode, info.st_uid, info.st_nlink)


def compact(sample, apply=False, workers=8):
    started = time.monotonic()
    require(sample in runner.PHYSICAL_SAMPLES and 1 <= workers <= 8, sample)
    base = DATA / sample
    manifests = base / 'manifests'
    merged = base / 'merge'
    folder = merged / TAG
    source = folder / 'segments.jsonl'
    target = merged / 'segments.jsonl'
    verified = folder / 'verified.json'
    for path in (DATA, base, merged, folder, manifests):
        require(stat.S_ISDIR(path.lstat().st_mode), path)
    metadata(verified)
    original = verified.read_bytes()
    proof = json.loads(original, object_pairs_hook=unique)
    records = checked_index(sample, folder, proof)

    def confirm(linked):
        require(verified.read_bytes() == original and sha(source.read_bytes()) == proof['sha256'],
                'index or merge verification changed')
        if linked:
            require(os.path.samestat(metadata(target), metadata(source)), target)

    def inventory():
        names = set(os.listdir(manifests))
        require(all(re.fullmatch('[0-9]{6}[.]json', n) and int(n[:6]) < COUNT for n in names),
                'unexpected file or active publisher in manifests')
        return sorted(names)

    published = os.path.lexists(target)
    confirm(published)
    names = inventory()
    require(published or len(names) == COUNT, 'missing individual records before first publication')
    print(sample, 'index', len(records), proof['sha256'], 'published', published,
          'individual', len(names), 'mode', 'apply' if apply else 'check', flush=True)

    def check(name):
        f = manifests / name
        with os.fdopen(os.open(f, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK), 'rb') as stream:
            st = os.fstat(stream.fileno())
            require(stat.S_ISREG(st.st_mode) and st.st_uid == os.getuid() and
                    st.st_nlink == 1 and 0 < st.st_size < 1024 * 1024, f)
            obj = json.load(stream, object_pairs_hook=unique)
            require(canonical(obj) == records[int(name[:6])], f'record mismatch {f}')
            require(signature(st) == signature(os.fstat(stream.fileno())), f)
        return signature(st)

    checked = {}

    def unlink(name):
        f = manifests / name
        require(signature(f.lstat()) == checked[name], f'changed after comparison {f}')
        f.unlink()

    with ThreadPoolExecutor(max_workers=workers) as pool:
        def batches(action):
            for start in range(0, len(names), 250):
                group = names[start:start + 250]
                result = list(pool.map(action, group))
                if action is check:
                    checked.update(zip(group, result))
                n = start + len(group)
                if n % 1000 == 0 or n == len(names) or n == 250:
                    print(sample, action.__name__, n, round(time.monotonic() - started, 1), 's', flush=True)

        # Do not change any directory entry until every JSON copy has been compared.
        batches(check)
        require(inventory() == names, 'manifest inventory changed')
        confirm(published)
        if apply:
            if not published:
                os.link(source, target, follow_symlinks=False)
            confirm(True)
            for i in (0, 4999, 5000, 9999):
                require(canonical(runner.frozen_record(target, i)) == records[i], i)
            batches(unlink)
            confirm(True)
            require(not inventory(), 'check for concurrent publisher')
    print(sample, 'verified', len(records), 'compared', len(checked),
          'removed', len(checked) if apply else 0, 'seconds', round(time.monotonic() - started, 1),
          flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sample', choices=tuple(runner.PHYSICAL_SAMPLES))
    parser.add_argument('--workers', type=int, choices=range(1, 9), default=8)
    parser.add_argument('--apply', action='store_true', help='link and prune after validation')
    args = parser.parse_args()
    compact(args.sample, args.apply, args.workers)
