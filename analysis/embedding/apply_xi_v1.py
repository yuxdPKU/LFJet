"""Apply the direct Xi v1 diagonal approximation once, after the prompt-only response solve."""
import csv, os, runpy, hashlib, json
from pathlib import Path
import numpy as np
import uproot
m=Path(os.environ['M'])
x=Path(os.environ['X'])
assert not Path('ratios.csv').exists()
for line in (x/'SHA256SUMS').read_text().splitlines():
    sha,name=line.split(maxsplit=1)
    assert hashlib.sha256((x/name.lstrip('*')).read_bytes()).hexdigest()==sha
def read(path):
    with open(path) as f:return list(csv.DictReader(f))
f=uproot.open(x/'XiFeedDown.root')
h=f['both/hC']
C=h.values().T
V=f['covariance/cells_C_joint'].values()
edges=np.array([.5,.8,1.1,1.4,1.8,2.2,3,4,5])
np.testing.assert_allclose(h.axes[0].edges(),edges)
np.testing.assert_allclose(h.axes[1].edges(),[5,7,10,15,20])
assert C.shape==(4,8) and V.shape==(32,32) and np.all((C>0)&(C<=1))
np.testing.assert_allclose(V,V.T,atol=1e-14)
assert np.linalg.eigvalsh(V).min()>-1e-12
jets=['5_7','7_10','10_15','15_20']
cells={(a['jet'].replace('-','_'),float(a['lo'])):a for a in read(x/'cells.csv') if a['sample']=='both'}
for k,coef in enumerate(C.flat):
    a=cells[jets[k//8],edges[k%8]]
    np.testing.assert_allclose([coef,V[k,k]**.5],[float(a['C']),float(a['C_se'])],rtol=1e-6)
Path('response_draws.npz').symlink_to(m/'response_draws.npz')
r=runpy.run_path(str(Path(__file__).with_name('solve_response.py')))
assert (m/'ratios.csv').read_bytes()==Path('ratios.csv').read_bytes()
assert (m/'responses.csv').read_bytes()==Path('responses.csv').read_bytes()
pre={(a['jet'],float(a['lo'])):a for a in read(m/'ratios.csv') if a['cone']=='in_jet'}
v,df,de=[np.stack([r['joint'][j][2][i] for j in jets]) for i in range(3)]
Y=v.copy()
Y[:,1]*=C
assert np.array_equal(Y[:,0],v[:,0])
def combine(a):return np.concatenate((a,a.sum(axis=0,keepdims=True)))
def ratio(a):return a[:,1]/(2*a[:,0])
before=ratio(combine(v));after=ratio(combine(Y))
np.testing.assert_allclose(after[:4],before[:4]*C)
def change(draw):
    z=draw.copy()
    z[:,1]*=C[:,:,None]
    z=combine(z)
    return ((z[:,1]-2*after[:,:,None]*z[:,0])/(2*combine(Y)[:,0,:,None])).reshape(40,-1)
J=np.zeros((40,32))
J[:32]=np.diag(before[:4].ravel())
for k in range(32):
    J[32+k%8,k]=v[k//8,1,k%8]/(2*combine(v)[4,0,k%8])
np.testing.assert_allclose(J@C.ravel(),after.ravel())
cov={'fit_given_C':np.cov(change(df)),'prompt_given_C':np.cov(change(de)),'C_given_yields':J@V@J.T}
cov['stat_given_C']=cov['fit_given_C']+cov['prompt_given_C']
rows=[]
for k,j in enumerate(jets+['5_20']):
    for i,lo in enumerate(edges[:-1]):
        a=pre[j,lo]
        np.testing.assert_allclose(before[k,i],float(a['unfold']))
        row=dict(jet=j,lo=lo,hi=edges[i+1],K=combine(Y)[k,0,i],B_before=combine(v)[k,1,i],B_after=combine(Y)[k,1,i],before=before[k,i],after=after[k,i],factor=after[k,i]/before[k,i],shift_pct=100*(after[k,i]/before[k,i]-1))
        row.update({n:np.sqrt(mat[k*8+i,k*8+i]) for n,mat in cov.items()})
        if k<4:np.testing.assert_allclose(row['stat_given_C'],C[k,i]*float(a['unfold_se']))
        rows.append(row)
with open('JC_Xi_v1.csv','w') as file:
    w=csv.DictWriter(file,list(rows[0]));w.writeheader();w.writerows(rows)
with uproot.recreate('JC_Xi_v1.root') as out:
    out.mktree('ratios',{k:'string' if k=='jet' else 'float64' for k in rows[0]}).extend({k:[a[k] for a in rows]for k in rows[0]})
    for name,mat in cov.items():out[name]=(mat,np.arange(41.),np.arange(41.))
    out['C_input']=(C.T,edges,np.array([5.,7.,10.,15.,20.]))
with uproot.open('JC_Xi_v1.root')as check:
    np.testing.assert_array_equal(check['ratios']['after'].array(library='np'),after.flatten())
print('VERIFIED',len(rows),C.min(),C.max())
for a in rows[-8:]:print(*(round(float(a[k]),6)for k in ['lo','before','after','stat_given_C','C_given_yields','shift_pct']))
