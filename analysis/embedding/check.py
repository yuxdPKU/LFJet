"""Check the generated ROOT and tabular JC outputs before publishing them."""
import csv
from pathlib import Path
import numpy as np
import ROOT as R

R.gROOT.SetBatch(True)
data = np.load('points.npz')
v, se, stat = data['v'], data['se'], data['stat']
assert v.shape == se.shape == (11, 5, 8)
assert np.all((v[:10] >= 0) & (v[:10] <= 1))
np.testing.assert_allclose(v[-1], v[8] / v[9])
np.testing.assert_allclose(stat[0], se[-1] / v[-1])
np.testing.assert_allclose(stat[2], np.hypot(stat[0], stat[1]), equal_nan=True)
with open('values.csv') as f:
    rows = list(csv.DictReader(f))
assert len(rows) == len({(r['jet'], r['pt']) for r in rows}) == 40
with open('differences.csv') as f:
    assert len(list(csv.DictReader(f))) == 288
file = R.TFile.Open('jet_bins.root')
assert file and not file.IsZombie()
for stem in ['14_tracking', '15_silicon_selection', '16_total',
             '17_precision', '18_precision_by_jet', 'contrast']:
    assert file.Get(stem).InheritsFrom('TCanvas')
    assert Path(stem + '.png').read_bytes().startswith(b'\x89PNG')
    assert Path(stem + '.pdf').read_bytes().startswith(b'%PDF')
file.Close()
print('Verified 40 bins, 288 contrasts and six canvases.', R.gROOT.GetVersion(), np.__version__)
