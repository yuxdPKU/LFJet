from study import *
# Approximate conditional resampling of the supplemental guard shift only.
# Hold the fitted central bins and the original response fixed.
rng=np.random.default_rng(20270101)
N=10000
external=z[:,:,9:,:].sum(2)
var=s2[:,:,9:,:].sum(2)
def gamma(avg,v):
 a=np.zeros((N,)+avg.shape)
 m=(avg>0)&(v>0)
 a[:,m]=rng.gamma(avg[m]**2/v[m],v[m]/avg[m],(N,m.sum()))
 return a
q=gamma(external,var)
q[:, :,1]=q[:,:,1].sum(axis=1,keepdims=True)
t=q[:,:,:,:][:,:,:,1:9]/q[:,:,:,9,None]
# Resample the data candidates under the common fixed inclusive peak and background shape.
a=np.genfromtxt('b.csv',delimiter=',',names=True)
a=a[(a['pt']>5)&(a['pt']<6)]
h=next(r for r in tail if r['jet']=='gt5' and r['low']=='5'and r['high']=='6'and r['species']=='b')
mu,sig,b,c=map(float,[h[k]for k in ['mean','sigma','b1','b2']])
control=np.zeros((N,5,2))
for j,jet in enumerate(jets[:4]):
 r=next(x for x in tail if x['species']=='k'and x['jet']==jet and x['low']=='5' and x['high']=='6')
 control[:,j,0]=np.maximum(0,rng.normal(float(r['yield']),float(r['se']),N))
 m=a['mass'][np.searchsorted([7,10,15,20],a['jet'])==j]
 x=(m-1.1)/.035
 f=np.exp(-.5*((m-mu)/sig)**2)/sig/np.sqrt(2*np.pi)
 back=3*((1-x)**2+2*b*x*(1-x)+c*x*x)/(.035*(1+b+c))
 diff=f/back-1;w=rng.poisson(1,(N,len(x)))
 l=np.zeros(N);u=np.ones(N)
 for _ in range(40):
  half=(l+u)/2;positive=(w*diff/(1+half[:,None]*diff)).sum(1)>0
  l[positive]=half[positive];u[~positive]=half[~positive]
 control[:,j,1]=half*w.sum(1)
def calc(control,t):
 inv=np.linalg.inv(A)
 h=np.einsum('jsab,njsb->njsa',inv,t)
 d=np.einsum('jsb,njsb->njs',g,h)
 ext=np.maximum((control-(g*X0).sum(-1))/(1-d),0)
 return X0[None]-h*ext[:,:,:,None]
def combine(x):
 a=x.sum(1)/br[None,:,None]
 return a[:,1]/(2*a[:,0])
def return_stats(mode,control,t):
 x=calc(control,t)
 r=combine(x)[:,-1]
 r0=combine(X0[None])[:,-1]
 print(mode,np.quantile(r,[.16,.5,.84]),(np.std(r,ddof=1) if len(r)>1 else None))
 return dict(mode=mode,p16=np.percentile(r,16),median=np.median(r),p84=np.percentile(r,84),se=(np.std(r,ddof=1) if len(r)>1 else None),baseline=r0[0])
fixed=np.zeros_like(control)
for a in details:
 if a['model']=='reference_test':
  j=jets.index(a['jet']);s=species.index(a['species'])
  fixed[:,j,s]=a['reco_56']
  if j==4:control[:,j,s]=a['reco_56']
T=external[:,:,1:9]/external[:,:,9,None];T[:,1]=external[:,1,1:9].sum(0)/external[:,1,9].sum()
np.testing.assert_allclose(combine(calc(fixed[:1],T[None]))[0,-1],results[55]['with_feed'])
out=[return_stats('transfer_only',fixed,t),return_stats('control_only',control,T[None]),return_stats('both',control,t)]
for val in [0,1]:
 fixed[:,4,:]=val
 out.append(return_stats('gt20_control_'+str(val),fixed[:1],T[None]))
save('sensitivity',out)
