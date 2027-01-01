"""Read the 94 self-contained ROOT files in deterministic run and segment order."""
from pathlib import Path as P
import collections, math, hashlib
import numpy as np
import uproot

def rows(tree):
    names = 'run event jetbin ptbin task control segment pt eta jetpt recobin Pshort w T M S K mass recopt'.split()
    if tree.name == 'responses':
        names.append('source')
    else:
        names.append('order')
    data = tree.arrays(names, library='np')
    for seq in zip(*(data[k].tolist() for k in names)):
        rec = dict(zip(names, seq))
        rec['run'] = str(rec['run'])
        rec['event'] = str(rec['event'])
        yield rec

def blocks(directory, inputs):
    files = sorted(directory.glob('responses_*.root'))
    assert len(files) == 94
    pilot = []
    q = {}
    seen = set()
    output = []

    def put(row):
        output.append(dict(zip('sample run segment j i task wf wp T M S K8 K10 P PM PS PK8 PK10 controlM controlK8'.split(), row)))
    counts = collections.Counter()
    ct = collections.Counter()
    jets = ['5-7', '7-10', '10-15', '15-20', 'gt20']
    edges = [0.3, 0.5, 0.8, 1.1, 1.4, 1.8, 2.2, 3, 4, 5, 6]

    def process(stream, label, u):
        hosts = set()
        sig = {}
        agg = {}
        for a in stream:
            j = int(a['jetbin'])
            i = int(a['ptbin'])
            task = a['task']
            c = int(a['control'])
            r = a['run']
            evt = a['event']
            assert r == u or label == 'pilot'
            hosts.add((r, evt))
            assert edges[i] < float(a['pt']) < edges[i + 1] and float(a['jetpt']) > 5 and (abs(float(a['eta'])) < 1.1)
            M, S, K = [int(a[x]) for x in 'MSK']
            b = int(a['recobin'])
            assert K <= S <= M <= 1 and int(a['T']) == 1
            p = float(a['Pshort'])
            coef = 0.497611 / 2.6844 if task.startswith('KS') else 1.115683 / 7.89
            assert abs(-math.expm1(-4.5 * coef / float(a['pt'])) - p) < 1e-07
            if K:
                assert 0 <= b <= 9 and edges[b] < float(a['recopt']) < edges[b + 1]
                assert 0.4 <= float(a['mass']) < 0.6 if task.startswith('KS') else 1.1 <= float(a['mass']) < 1.135
            key = (r, evt, task)
            val = (i, j, a['pt'], a['Pshort'], a['segment'])
            if key in sig:
                old, ctrl = sig.pop(key)
                assert val == old and c != ctrl
            else:
                sig[key] = (val, c)
            ct[label, c] += 1
            if i in (0, 9):
                assert label == 'pilot'
                continue
            w0, wp = q[r, j, task, i]
            if label != 'pilot':
                assert math.isclose(w0, float(a['w']), rel_tol=1e-08)
            k = K * (1 <= b <= 8)
            akey = (label, r, a['segment'], j, i, task, w0, wp)
            arr = agg.setdefault(akey, [0] * 12)
            if c:
                arr[10] += M
                arr[11] += k
                continue
            counts[label, j, i, task] += 1
            for ix, v in enumerate((1, M, S, k, K, p, p * M, p * S, p * k, p * K)):
                arr[ix] += v
        assert not sig
        assert not seen.intersection(hosts)
        seen.update(hosts)
        for key, z in agg.items():
            put([*key, *z])
    for path in files:
        run = path.stem.split('_')[-1]
        inputs[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        with uproot.open(path) as f:
            t = f['weights'].arrays(library='np')
            for j, i, task, w0, wp in zip(*(t[k].tolist() for k in ('jetbin', 'ptbin', 'task', 'wf', 'wp'))):
                assert wp > 0 and w0 > 0
                q[run, j, task, i] = (w0, wp)
            pilot.extend(rows(f['pilot']))
            main, high = ([], [])
            for a in rows(f['responses']):
                assert a['source'] == int(a['jetpt'] > 20)
                (high if a['source'] else main).append(a)
            process(main, 'r1', run)
            process(high, 'gt20jc', run)
    assert sorted((a['order'] for a in pilot)) == list(range(7680))
    process(sorted(pilot, key=lambda a: a['order']), 'pilot', None)
    assert len(seen) == 392800
    for label, n in [('pilot', 3840), ('r1', 1555936), ('gt20jc', 5984)]:
        assert ct[label, 0] == ct[label, 1] == n
    output.sort(key=lambda a: ['r1', 'gt20jc', 'pilot'].index(a['sample']))
    print('Verified paired rows and unique hosts', ct, len(seen))
    return output

def results():
    """Read efficiency and contrast arrays from the numeric ROOT result."""
    with uproot.open('efficiencies.root') as f:
        t = f['efficiencies'].arrays(library='np')
        assert np.array_equal(t['jetbin'] * 8 + t['ptbin'] - 1, np.arange(40))
        a = f['differences'].arrays(library='np')
    names = [x + '_' + s for x in ('A', 'pair', 'silicon', 'selection', 'total') for s in ('KS', 'Bavg')] + ['ratio']

    def grid(keys):
        return np.stack([t[k].reshape(5, 8) for k in keys])
    data = dict(v=grid(names), se=grid([k + '_se' for k in names]), stat=grid(['emb_rel', 'fit_rel', 'stat_rel']))
    return (data, [dict(zip(a, row)) for row in zip(*a.values())])
