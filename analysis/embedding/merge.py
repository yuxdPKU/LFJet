"""Merge validated unit records directly into one ROOT TTree per run."""
import os, csv, json, hashlib, gzip, collections, math, time, concurrent.futures
from pathlib import Path as P
import uproot, numpy as np, sys
from pathlib import Path
import argparse, shutil
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--from-root', type=P, help='Reuse original formal response trees instead of rereading the production units')
parser.add_argument('--output', type=P, required=True)
parser.add_argument('--run', help='Optional single-run check')
args = parser.parse_args()
dst = args.output
dst.mkdir(parents=True, exist_ok=True)
d = P(os.environ.get('D', '/sphenix/u/xyu3/hftg01/LFJet/embedding'))
g = P(__file__).resolve().parent
if not os.environ.get('D'):
    os.environ['D'] = '/sphenix/u/xyu3/hftg01/LFJet/embedding'

def read(p):
    return list(csv.DictReader(p.open()))

def obj(p):
    return json.loads(p.read_text())

def merge(j):
    label, r, unit, tasks = j
    d = r / 'units' / unit
    rows = read(d / 'events.csv')
    h = {int(a['event']): a for a in rows}
    assert len(h) == len(rows)
    keys = set()
    answer = []
    for name in [*tasks, 'DATA']:
        f = d / ('B_' + name + '_responses.csv')
        data = read(f)
        assert len(data) == len(h) * (len(tasks) if name == 'DATA' else 1), f
        for a in data:
            evt = int(a['event'])
            v = h[evt]
            task = a['task']
            c = int(a['control'])
            assert (evt, task, c) not in keys and task in tasks and (c == int(name == 'DATA')) and (c or task == name)
            keys.add((evt, task, c))
            assert all((a[k] == v[k] for k in ['run', 'segment', 'jetbin', 'unit', 'psu'])) and a['ptbin'] == v['truth_bin']
            assert int(a['K']) <= int(a['S']) <= int(a['M']) <= int(a['T']) == 1 and int(a['K']) >= 0
            assert float(a['w']) > 0 and 0 < float(a['Pshort']) <= 1 and (0 <= float(a['Lxy']) <= 4.500001) and (float(a['dr']) < 0.4)
            assert unit == a['unit'] and int(a['jetbin']) == sum((float(a['jetpt']) > b for b in (7, 10, 15, 20)))
            answer.append(a)
    return (list(h), answer)
strings = set('psu linked unit task ids selected ref residuals'.split())
floats = set('w recopt mass jetpt pt eta dr Lxy Pshort'.split())
integers = set('run event segment slot batch'.split())
flags = set('jetbin recobin fit_mass gt10 control ptbin T M S K KFP common amb'.split())

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def export(run, units):
    cols = collections.defaultdict(list)
    origins = []
    seen_hosts = set()
    counts = []
    for source, (label, r, unitmap) in enumerate(units):
        seen_run = set()
        n = 0
        for u, t in unitmap.items():
            hosts, res = merge((label, r, u, t))
            assert not seen_hosts.intersection(hosts)
            seen_hosts.update(hosts)
            seen_run.update(hosts)
            for record in res:
                assert set(record) == strings | floats | integers | flags
                for field, val in record.items():
                    cols[field].append(val)
                origins.append(source)
                n += 1
        assert seen_run == {int(a['event']) for a in read(r / 'hosts' / run / 'selected.csv')}
        counts.append(n)
    columns = cols
    seen = set()
    hosts = set()
    arrays = {}
    types = {}
    for k, v in columns.items():
        if k in strings:
            types[k] = 'string'
            arrays[k] = v
        elif k in floats:
            types[k] = 'float64'
            arrays[k] = np.array([s if s else 'nan' for s in v], dtype='float64')
        else:
            types[k] = 'int32' if k in integers else 'int8'
            arrays[k] = np.array(v, dtype=types[k])
    a = arrays
    types['source'] = 'int8'
    a['source'] = np.repeat(np.array([0, 1], dtype='int8'), counts)
    assert np.all(a['run'] == int(run)) and np.all((a['jetpt'] > 20) == (a['source'] == 1))
    for e, t, c, s in zip(a['event'], a['task'], a['control'], a['source']):
        assert c in (0, 1) and (not s or t.endswith('_JC'))
        key = (e, t, c)
        assert key not in seen
        seen.add(key)
        hosts.add(e)
    assert all(((e, t, 1 - c) in seen for e, t, c in seen))
    name = dst / f'responses_{run}.root'
    tmp = name.with_suffix('.part')
    if not name.exists():
        with uproot.recreate(tmp, compression=uproot.ZSTD(6)) as f:
            tree = f.mktree('responses', types, title='LFJet BC0 injection and data-only controls')
            tree.extend(a)
            add_support(f, run)
    with uproot.open(name if name.exists() else tmp) as f:
        tree = f['responses']
        assert tree.classname == 'TTree' and tree.num_entries == sum(counts) and (set(tree.keys()) == set(types))
        back = tree.arrays(library='np')
        for k in a:
            if k in strings:
                assert back[k].tolist() == a[k], k
            else:
                np.testing.assert_array_equal(back[k], a[k])
    if not name.exists():
        tmp.rename(name)
    return [run, len(hosts), *counts, name.stat().st_size, digest(name)]
pilot = d / 'jc1280_20261231_v1'
pool = {(a['run'], int(a['jetbin'])): int(a['N']) for a in read(pilot / 'pool.csv')}
ph = read(pilot / 'draw.csv')
npil = collections.Counter(((a['run'], int(a['jetbin'])) for a in ph))
seen = {(a['run'], a['event']) for a in ph}
assert len(seen) == 1280
q = {}
for label in ['r1', 'gt20jc']:
    base = g / 'out' / ('lfp2_20261231_' + label)
    prob = obj(base / 'prob.json')
    design = obj(base / 'design.json')
    for u, h in design.items():
        for x in h['strata']:
            j = x['bin']
            if not x['n']:
                continue
            for task, b in prob[str(j)].items():
                for i, p in b.items():
                    N = pool[u, j]
                    m = npil[u, j]
                    q[u, j, task, int(i)] = ((N - m) / (x['n'] * p), N / (x['n'] * p + (m * 0.1 if task.endswith('JC') else 0)))
pilot_rows = collections.defaultdict(list)
for order, rec in enumerate(read(pilot / 'analysis1/responses.csv')):
    pilot_rows[rec['run']].append(dict(rec, order=order))

def add_support(f, run):
    records = pilot_rows[run]
    assert len(records) > 0
    definitions = {k: 'string' if k in strings else 'float64' if k in floats else 'int32' for k in records[0]}
    t = f.mktree('pilot', definitions)
    t.extend({k: [rec[k] for rec in records] if typ == 'string' else np.array([rec[k] if rec[k] != '' else np.nan for rec in records], dtype=typ) for k, typ in definitions.items()})
    lines = [(j, i, task, wf, wp) for (r, j, task, i), (wf, wp) in q.items() if r == run]
    types = {'jetbin': 'int32', 'ptbin': 'int32', 'task': 'string', 'wf': 'float64', 'wp': 'float64'}
    t = f.mktree('weights', types)
    t.extend({k: list(a) if types[k] == 'string' else np.array(a, dtype=types[k]) for k, a in zip(types, zip(*lines))})

def upgrade(run, src):
    name = dst / f'responses_{run}.root'
    path = src / name.name
    assert digest(path) == checks[run]
    tmp = name.with_suffix('.part')
    if not name.exists():
        shutil.copyfile(path, tmp)
        with uproot.update(tmp) as f:
            add_support(f, run)
    with uproot.open(path) as f, uproot.open(name if name.exists() else tmp) as out:
        assert set(out['responses'].keys()) == set(f['responses'].keys())
        a = f['responses'].arrays(library='np')
        b = out['responses'].arrays(library='np')
        for k in a:
            np.testing.assert_array_equal(a[k], b[k])
        assert np.all(b['run'] == int(run))
        assert out['pilot'].num_entries == len(pilot_rows[run])
        assert out['weights'].num_entries > 0
        counts = np.bincount(b['source'], minlength=2)
        hosts = len(set(b['event']))
    if not name.exists():
        tmp.rename(name)
    return [run, hosts, *counts, name.stat().st_size, digest(name)]
if args.from_root:
    checks = {a['run']: a['root_sha256'] for a in read(args.from_root / 'manifest.csv')}
    assert len(checks) == 94
    runs = [args.run] if args.run else sorted(checks)
    rows = [upgrade(run, args.from_root) for run in runs]
else:
    byrun = collections.defaultdict(list)
    for label in ['r1', 'gt20jc']:
        r = P(os.environ['D']) / ('lfp2_20261231_' + label)
        proof = obj(r / 'verified.json')
        assert hashlib.sha256((r / 'jobs.json').read_bytes()).hexdigest() == proof['manifest']
        m = obj(r / 'jobs.json')
        ok = {p.name for p in (r / 'done').iterdir()}
        assert not set(m) - ok
        units = collections.defaultdict(list)
        for k, a in m.items():
            if k[0] == 'B':
                for u, t in a['parts']:
                    units[u].append(t)
        assert len(units) == proof['units']
        groups = collections.defaultdict(dict)
        for u, ts in units.items():
            assert ts.count('DATA') == 1 and len(ts) == len(set(ts))
            groups[u[1:6] if label == 'r1' else u[2:7]][u] = [x for x in ts if x != 'DATA']
        assert len(groups) == 94
        for run, unitmap in groups.items():
            byrun[run].append((label, r, unitmap))
    assert len(byrun) == 94
    runs = [args.run] if args.run else sorted(byrun)
    rows = []
    for run in runs:
        assert len(byrun[run]) == 2
        row = export(run, byrun[run])
        rows.append(row)
        print(row, flush=True)
if not args.run:
    totals = [sum((row[i] for row in rows)) for i in range(1, 4)]
    assert totals == [391520, 3111872, 11968]
    with (dst / 'manifest.tmp').open('w') as f:
        w = csv.writer(f)
        w.writerow(['run', 'hosts', 'main_rows', 'overflow_rows', 'root_bytes', 'root_sha256'])
        w.writerows(rows)
    (dst / 'manifest.tmp').replace(dst / 'manifest.csv')
