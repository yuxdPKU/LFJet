"""Rebuild jet-cone efficiencies and paired statistical errors from per-run ROOT trees."""
import os, csv, uproot, prepare, collections, hashlib, json
from pathlib import Path
import numpy as np
base = Path(os.environ['LF_ROOTS'])
fits = Path(os.environ['LF_FITS'])

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as source:
        for chunk in iter(lambda: source.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()
inputs = {}
# Preserve the full block order, including PC rows, to reproduce paired draws.
groups = collections.defaultdict(list)
ids = {}
for a in prepare.blocks(base,inputs):
        h = ids.setdefault((a['run'], a['segment']), len(ids))
        if a['task'].endswith('_JC'):
            groups[int(a['j']), int(a['i']) - 1, ['KS_JC', 'L_JC', 'AL_JC'].index(a['task'])].append([h] + [float(a[k]) * float(a['wp']) for k in ('T', 'M', 'S', 'K8', 'PK8')])
if len(ids) != 31067 or len(groups) != 120:
    raise ValueError('Expected the complete 94-run JC and pilot snapshot')
rng = np.random.default_rng(20270101)
N = 10000
m = np.empty((len(ids), N), dtype='int8')
for i in range(0, len(ids), 256):
    m[i:i + 256] = rng.poisson(1, m[i:i + 256].shape)
# Dimensions are jet, species, truth bin, weighted counters and central plus replicas.
x = np.zeros((5, 3, 8, 5, N + 1))
for (j, i, s), v in groups.items():
    a = np.asarray(v)
    z = np.zeros((5, N + 1))
    z[:, 0] = a[:, 1:].sum(0)
    for k in range(0, len(a), 512):
        b = a[k:k + 512]
        z[:, 1:] += b[:, 1:].T @ m[b[:, 0].astype(int)].astype(float)
    assert np.all(z[0] > 0)
    x[j, s, i] = z / z[0]
assert len(groups) == 120
# Charge average after normalization. Pshort applies only to the final total.
t, p, s, k, e = np.stack([x[:, 0], x[:, 1:].mean(1)], axis=1).transpose(3, 0, 1, 2, 4)
with np.errstate(divide='ignore', invalid='ignore'):
    u = np.stack([t / t, p / t, s / p, k / s, e / t])
    r = e[:, 0] / e[:, 1]
if not np.isfinite(u).all() or not np.isfinite(r).all():
    raise ValueError('Undefined bootstrap ratios')
jets = ['5_7', '7_10', '10_15', '15_20', 'gt20']
pts = '0.5-0.8 0.8-1.1 1.1-1.4 1.4-1.8 1.8-2.2 2.2-3 3-4 4-5'.split()

def read_fit(j):
    path = fits / ('jet_pt_' + j) / 'R04/in_jet/yield_comparison.csv'
    inputs[str(path)] = digest(path)
    with path.open() as handle:
        data = list(csv.DictReader(handle))
    table = {(float(a['pt_low']), float(a['pt_high'])): a for a in data}
    if len(data) != 8 or len(table) != 8:
        raise ValueError(path)
    result = []
    for interval in pts:
        row = table[tuple(map(float, interval.split('-')))]
        ratio = float(row['LambdaSumOver2Kshort'])
        error = float(row['LambdaSumOver2Kshort_error'])
        result.append(error / ratio if np.isfinite([ratio, error]).all() and ratio > 1e-06 and (error > 0) else np.nan)
    return result
fit = np.array([read_fit(j) for j in jets])
Path('inputs.json').write_text(json.dumps(dict(sha256=inputs, replicas=N, seed=20270101, blocks=len(ids)), indent=2))
Y = np.concatenate([u.reshape(5, 5, 2, 8, -1).transpose(0, 2, 1, 3, 4).reshape(10, 5, 8, -1), r[None]])
V = Y[..., 0]
B = Y[..., 1:]
S = B.std(-1, ddof=1)
er = S[-1] / V[-1]

names = [a + '_' + b for a in ['A', 'pair', 'silicon', 'selection', 'total'] for b in ['KS', 'Bavg']] + ['ratio']
# The ROOT trees are the sole plotting inputs. CSVs are optional review exports.
stat = np.stack([er, fit, np.hypot(er, fit)])
data = dict(jetbin=np.repeat(np.arange(5,dtype='i4'),8), ptbin=np.tile(np.arange(1,9,dtype='i4'),5))
for n,key in enumerate(names):
    data[key]=V[n].ravel()
    data[key+'_se']=S[n].ravel()
for key,a in zip(['emb_rel','fit_rel','stat_rel'],stat):
    data[key]=a.ravel()
d = []
for q in range(2, 11):
    for j in range(1, 5):
        for i in range(8):
            z = Y[q, j, i] - Y[q, 0, i]
            se = z[1:].std(ddof=1)
            d.append(([names[q], jets[j], jets[0], pts[i], z[0], se, z[0] / se], (z[1:] - z[0]) / se))
thr = np.quantile(np.max(np.abs([t for _, t in d]), axis=0), 0.95)
print('thr', thr)
contrasts=[row+[thr] for row,_ in sorted(d,key=lambda z:-abs(z[0][-1]))]
fields=['quantity','jet1','jet2','pt','delta','paired_se','z','simultaneous95_threshold']
with uproot.recreate('efficiencies.root', compression=uproot.ZSTD(6)) as f:
    f.mktree('efficiencies',{k:x.dtype for k,x in data.items()}).extend(data)
    f.mktree('differences',{k:'string' if i<4 else 'float64' for i,k in enumerate(fields)}).extend(
        {k:list(v) if i<4 else np.array(v) for i,(k,v) in enumerate(zip(fields,zip(*contrasts)))})
if os.environ.get('LF_EXPORT_CSV')=='1':
    with open('values.csv','w') as h:
        w=csv.writer(h)
        w.writerow(['jet','pt']+list(data)[2:])
        for k in range(40):
            w.writerow([jets[k//8],pts[k%8]]+[data[name][k]for name in list(data)[2:]])
    with open('differences.csv','w') as h:
        w=csv.writer(h)
        w.writerow(fields)
        w.writerows(contrasts)
