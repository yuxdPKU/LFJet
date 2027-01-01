"""Pre-feed-down results. Fixed reconstructed jet, central 8-bin particle response."""
import os,csv,json,hashlib
import numpy as np
import uproot
from pathlib import Path
jets=['5_7','7_10','10_15','15_20','gt20']
cones=['in_jet','pc_plus','pc_minus']
edges=np.array([.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.])
br=np.array([.692,.641])
R=np.load('response_draws.npz')['R']
root=uproot.recreate('momentum.root')
tables=[];matrices=[];quality=[];joint={};fits={}
rng=np.random.default_rng(271001)
def save(name,table):
    with open(name+'.csv','w')as f:
        w=csv.DictWriter(f,list(table[0]));w.writeheader();w.writerows(table)
    types={k:'string' if isinstance(v,str) else 'float64' for k,v in table[0].items()}
    root.mktree(name,types).extend({k:[r[k] for r in table] if v=='string' else np.array([r[k] for r in table],float)for k,v in types.items()})

def ratio(x):
    return x[1]/(2*x[0])
def linear(x,dx):
    return (dx[1]-(x[1]/x[0])[:,None]*dx[0])/(2*x[0,:,None])
def report(j,c,raw,diag,unf,bad,width):
    # dim 0 is species, dim 1 is momentum. Each tuple holds yields and two sets of perturbations.
    entries=[]
    for x,fit,emb in [raw,diag,unf]:
        entries.append((ratio(x),linear(x,fit),linear(x,emb)))
    delta=tuple(a-b for a,b in zip(entries[2],entries[1]))
    entries.append(delta)
    tag=j+'_'+c
    for i in range(width):
        row=dict(jet=j,cone=c,lo=edges[i],hi=edges[i+1],range_bins=width)
        flags=[]
        if width<8:flags.append('restricted_PC')
        if bad:flags.append('weak_fit_in_vector')
        if not np.isfinite(entries[0][0][i]) or raw[0][1,i]<1e-6:flags.append('boundary_fit')
        if np.any(unf[0][:,i]<=0):flags.append('nonpositive')
        for name,(y,df,de) in zip(['raw','eff','unfold','difference'],entries):
            a=df[i].std(ddof=1);b=de[i].std(ddof=1)
            row.update({name:y[i],name+'_fit':a,name+'_emb':b,name+'_se':np.hypot(a,b)})
        row['shift_pct']=100*row['difference']/row['eff'] if row['eff']>1e-6 else np.nan
        for k,name in enumerate(('Kshort','LambdaSum')):
            row[name+'_raw']=raw[0][k,i]
            row[name+'_eff']=diag[0][k,i]
            row[name+'_unfold']=unf[0][k,i]
        row['flags']=' '.join(flags) or 'ok'
        tables.append(row)
    for method,(y,df,de) in zip(['raw','eff','unfold','difference'],entries):
        root[tag+'_'+method+'_cov']=(np.cov(df)+np.cov(de),edges[:width+1],edges[:width+1])

for j,jet in enumerate(jets):
 for c,cone in enumerate(cones):
    if j==4 and c:continue
    path=Path(os.environ['LF_FITS'])/('jet_pt_'+jet)/'R04'/cone/'yield_comparison.csv'
    fits[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
    data=list(csv.DictReader(path.open()))
    np.testing.assert_allclose([[float(a['pt_low']),float(a['pt_high'])]for a in data],np.stack([edges[:-1],edges[1:]],1))
    y,se=[np.array([[float(a[s+k])for a in data]for s in ('Kshort','LambdaPlusLambdaBar')])for k in ('','_error')]
    finite=np.all(np.isfinite(y+se)&(se>0),axis=0)
    n=int(finite.sum())
    assert n>0 and finite[:n].all() and (n==8 or c>0),(jet,cone,finite)
    y=y[:,:n];se=se[:,:n]
    bad=bool(np.any(y<1e-6))
    mat=np.stack((R[j,c,0],R[j,c,1:].mean(axis=0)))
    A=mat[:,0]
    for k,sp in enumerate(['Kshort','LambdaSum']):
        H=A[k];M=H/H.sum(0)
        root[jet+'_'+cone+'_'+sp+'_response']=(H.T,edges,edges)
        root[jet+'_'+cone+'_'+sp+'_migration']=(M.T,edges,edges)
        for i in range(8):
            for l in range(8):
                matrices.append(dict(jet=jet,cone=cone,species=sp,truth_bin=i+1,reco_bin=l+1,response=H[l,i],response_se=mat[k,1:,l,i].std(ddof=1),conditional=M[l,i]))
    # Use a restricted response only for a diagnostic where PC tail fits are missing.
    mat=mat[:,:,:n,:n]
    A=mat[:,0];eff=A.sum(1)
    dy=se[:,:,None]*rng.normal(size=(*y.shape,10000))
    raw=(y,dy,np.zeros_like(dy))
    results=[]
    for method in ('eff','unfold'):
        nom=A if method=='unfold' else np.stack([np.diag(z)for z in eff])
        inv=np.linalg.inv(nom)
        x=(inv@y[...,None])[...,0]
        fit=inv@dy
        fluct=mat[:,1:]-A[:,None]
        if method=='unfold':
            rhs=np.einsum('sbij,sj->sib',fluct,x)
        else:rhs=fluct.sum(2).transpose(0,2,1)*x[:,:,None]
        emb=-inv@rhs
        results.append((x/br[:,None],fit/br[:,None,None],emb/br[:,None,None]))
    diag,unf=results
    residual=np.max(abs((A@(unf[0]*br[:,None])[...,None])[...,0]-y))
    assert residual<1e-6
    quality.append(dict(jet=jet,cone=cone,width=n,condition_K=np.linalg.cond(A[0]),condition_B=np.linalg.cond(A[1]),residual=residual,weak=int(bad)))
    report(jet,cone,raw,diag,unf,bad,n)
    if c==0:joint[jet]=(raw,diag,unf)
for count,label in [(4,'5_20'),(5,'gt5')]:
    arr=[joint[k]for k in jets[:count]]
    report(label,'in_jet',*[tuple(np.sum([one[m][i]for one in arr],axis=0)for i in range(3))for m in range(3)],count==5,8)
save('ratios',tables);save('responses',matrices);save('validation',quality)
root.close()
Path('fit_inputs.json').write_text(json.dumps(fits,indent=2))
print('cells',len(tables),'nonpositive',[(t['jet'],t['cone'],t['lo'])for t in tables if 'nonpositive' in t['flags']])
print('max residual',max(q['residual']for q in quality))
