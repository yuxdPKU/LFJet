"""Build paired response draws. Matrix rows are reco, columns truth."""
import numpy as np,uproot
from pathlib import Path
q=np.load('cells.npz')
keys=q['keys'];v=q['counts']
rng=np.random.default_rng(20270101)
m=np.empty((int(q['n']),10000),dtype='int8')
for i in range(0,len(m),256):
    m[i:i+256]=rng.poisson(1,m[i:i+256].shape)
# Place the estimates and draws in one array, with central at index 0.
R=np.zeros((5,3,3,10001,8,8))
for j,c,s,i in np.unique(keys[:,:4],axis=0):
    sel=np.all(keys[:,:4]==[j,c,s,i],axis=1)
    vals=v[sel];ids=keys[sel,-1]
    z=np.zeros((9,10001));z[:,0]=vals.sum(axis=0)
    for k in range(0,len(vals),512):
        b=slice(k,k+512)
        z[:,1:]+=vals[b].T@m[ids[b]].astype(float)
    assert np.all(z[0]>0)
    R[j,c,s,:,:,i]=(z[1:]/z[0]).T
old=uproot.open('../jet_pt_root_20270101/efficiencies.root')['efficiencies'].arrays(library='np')
for s,x in zip(['KS','Bavg'],[R[:,0,0],R[:,0,1:].mean(1)]):
    t=x.sum(-2)
    print(s,'max column residual',np.max(abs(t[:,0].ravel()-old['total_'+s])))
    np.testing.assert_allclose(t[:,0].ravel(),old['total_'+s],rtol=1e-10)
    np.testing.assert_allclose(t[:,1:].std(1,ddof=1).ravel(),old['total_'+s+'_se'],rtol=1e-10)
np.savez_compressed('response_draws.npz',R=R)
print('completed',R.shape)
