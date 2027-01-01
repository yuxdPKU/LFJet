"""Upper-edge sensitivity test for JC. All ratios are pre-feed-down."""
from pathlib import Path as P
import csv,numpy as np
def read(p):return list(csv.DictReader(open(p)))
def save(p,x):
 with open(p+'.csv','w') as f:
  w=csv.DictWriter(f,list(x[0]));w.writeheader();w.writerows(x)
jets=['5_7','7_10','10_15','15_20','gt20']
species=['Kshort','LambdaSum']
br=np.array([.692,.641])
raw=read('../ratios.csv')
ri=read('../responses.csv')
tail=read('tail_fits.csv')
shared=read('shared.csv')
upper=read('upperrow.csv')
joint=read('joint_JC.csv')
counters=[];details=[];results=[]
A=np.zeros((5,2,8,8));Y=np.zeros((5,2,8));g=np.zeros_like(Y)
for j,jet in enumerate(jets):
 for s,name in enumerate(species):
  for a in ri:
   if a['jet']==jet and a['cone']=='in_jet' and a['species']==name:A[j,s,int(a['reco_bin'])-1,int(a['truth_bin'])-1]=float(a['response'])
  Y[j,s]=[float(a[name+'_raw'])for a in raw if a['jet']==jet and a['cone']=='in_jet']
  for a in upper:
   if int(a['jetbin'])==j and (a['task']!='KS_JC')==s:
    g[j,s,int(a['truth'])-1]+=float(a['to9'])/float(a['den'])/(1+s)
def getmc(src='primary',wt='sumw',top=10):
 z=np.zeros((5,2,11,11))
 for a in joint:
  if a['state']!='II' or (src=='primary' and a['source']!='0'):continue
  j=int(a['jet'])-1;i=int(a['i']);r=int(a['r'])
  if 1<=i<=top and 1<=r<=10:z[j,int(a['pdg']!='310'),i,r]+=float(a[wt])
 return z
z=getmc();n=getmc(wt='raw');s2=getmc(wt='event_sumw2')
for j,jet in enumerate(jets):
 for s,sp in enumerate(species):
  def counts(t,r):return t[j,s,9:,r].sum()
  counters.append(dict(jet=jet,species=sp,from_5_6=int(n[j,s,9,8]),from_above6=int(n[j,s,10,8]),mc_reco56=int(counts(n,9)),weighted_feed=counts(z,8),weighted_guard=counts(z,9),weighted_diagonal=z[j,s,8,8],out_to56=g[j,s,7],t_local=counts(z,8)/counts(z,9)))
save('counts',counters)
def solve(mat,x):return np.linalg.solve(mat,x[...,None])[...,0]
X0=solve(A,Y)
for j,jet in enumerate(jets):
 for s,name in enumerate(species):
  np.testing.assert_allclose(X0[j,s]/br[s],[float(a[name+'_unfold']) for a in raw if a['jet']==jet and a['cone']=='in_jet'],rtol=1e-10)
def model(tag,mc=z,pool=True,shape='5',scaleB=1.,scaleK=1.,anchor=False,leak=1.,high=False):
 ext=mc[:,:,9:,:].sum(2)
 # Transfer from reconstructed 5-6 yield of truth >5 to each central reco row.
 T=ext[:,:,1:9]/ext[:,:,9,None]
 if pool:T[:,1]=ext[:,1,1:9].sum(0)/ext[:,1,9].sum()
 T*=np.array([scaleK,scaleB])[None,:,None]
 x=X0.copy()
 for j,jet in enumerate(jets):
  for s,sp in enumerate(species):
   h=next(a for a in tail if a['species']=='kb'[s] and a['jet']==jet and a['low']=='5' and a['high']=='6')
   a=A[j,s];y=Y[j,s];t=T[j,s];G=g[j,s]*leak
   if j==4 or anchor:
    # Fallback in the absence of an independently fitted guard yield.
    u=ext[j,s,9]/mc[j,s,8,8]*a[7,7]
    m=a.copy();m[:,7]+=u*t
    x[j,s]=solve(m,y)
    outside=x[j,s,7]*u
    norm=outside+G@x[j,s]
   else:
    norm=float(h['yield']) if s==0 or shape=='free' else float(next(a['yield']for a in shared if a['template']==shape and a['jet']==jet))
    m=np.block([[a,t[:,None]],[G[None,:],np.ones((1,1))]])
    v=solve(m,np.r_[y,norm])
    outside=max(v[-1],0.)
    x[j,s]=v[:-1] if v[-1]>=0 else X0[j,s]
   np.testing.assert_allclose(a@x[j,s]+t*outside,y,atol=1e-7)
   details.append(dict(model=tag,jet=jet,species=sp,normalization='MC diagonal' if j==4 or anchor else 'data',reco_56=norm,leakage=G@x[j,s],external_56=outside,transfer=t[7],feed_45=t[7]*outside,observed_45=y[7]))
 def ratio(a):return a[1]*br[0]/(2*a[0]*br[1])
 for j,jet in enumerate(jets+['5_20','gt5']):
  v,w=(x[j],X0[j])if j<5 else (x[:j-1].sum(0),X0[:j-1].sum(0))
  for i,(r,r0) in enumerate(zip(ratio(v),ratio(w))):
   results.append(dict(model=tag,jet=jet,bin=i+1,baseline=r0,with_feed=r,shift=r-r0,percent=(r/r0-1)*100 if r0>0 else None))
model('reference_test')
model('B_local',pool=False)
model('B_alternate_shape',shape='4')
model('B_free_shape',shape='free')
model('primary_56_only',getmc(top=9))
model('all_origins',getmc(src='all'))
model('unweighted',getmc(wt='raw'))
model('MC_diagonal',pool=False,anchor=True)
model('no_B_feed',scaleB=0)
model('double_B_feed',scaleB=2)
model('no_upscatter',leak=0)
model('double_upscatter',leak=2)
save('scenarios',results);save('feed',details)
for a in results:
 if a['bin']==8 and (a['jet']=='gt5' or a['model']=='reference_test'):print(a['model'],a['jet'],a['baseline'],a['with_feed'],a['percent'])
print('B effective numerator, denominator',*[z[:,1,9:,r].sum()**2/s2[:,1,9:,r].sum() for r in (8,9)])
