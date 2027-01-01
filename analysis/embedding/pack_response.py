"""Pack weighted truth-to-reco cells with the original physical block order."""
import os,json,csv,hashlib
import numpy as np
import uproot
from pathlib import Path
from prepare import blocks,rows

roots=Path(os.environ["LF_ROOTS"])
inputs={}
cells=blocks(roots,inputs)
ids={}
agg={}
totals=np.zeros((5,3,3,8),int)
for a in cells:
    b=ids.setdefault((a['run'],a['segment']),len(ids))
    s,c=a['task'].split('_')
    key=(a['j'],['JC','PCp','PCm'].index(c),['KS','L','AL'].index(s),a['i']-1)
    totals[key]+=a['K8']
    t=agg.setdefault((*key,b),np.zeros(9))
    t[0]+=a['T']*a['wp']
assert len(ids)==31067
for path in sorted(roots.glob('responses_*.root')):
    with uproot.open(path) as f:
        w=f['weights'].arrays(library='np')
        weights={(j,i,t):p for j,i,t,p in zip(w['jetbin'],w['ptbin'],w['task'],w['wp'])}
        for name in ['responses','pilot']:
            for a in rows(f[name]):
                if a['control'] or not a['K'] or not 1<=a['recobin']<=8 or not 1<=a['ptbin']<=8:continue
                s,c=a['task'].split('_')
                key=(a['jetbin'],['JC','PCp','PCm'].index(c),['KS','L','AL'].index(s),a['ptbin']-1)
                totals[key]-=1
                b=ids[a['run'],a['segment']]
                agg[(*key,b)][a['recobin']]+=weights[a['jetbin'],a['ptbin'],a['task']]*a['Pshort']
assert (totals==0).all()
np.savez_compressed('cells.npz',keys=np.array(list(agg)),counts=np.array(list(agg.values())),n=len(ids))
Path('input_hashes.json').write_text(json.dumps(inputs,indent=2))
print('Rows and K8 checked',len(agg))
