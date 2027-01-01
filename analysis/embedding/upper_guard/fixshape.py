import csv,numpy as np,math
fits=list(csv.DictReader(open('tail_fits.csv')))
jets=['5_7','7_10','10_15','15_20','gt20']
def weight(z,a):
 lo,hi=1.1,1.135
 x=(z-lo)/(hi-lo)
 mu,w,b,c=map(float,[a[k]for k in ['mean','sigma','b1','b2']])
 sig=np.exp(-.5*((z-mu)/w)**2)/w/math.sqrt(2*math.pi)
 bg=3*((1-x)**2+2*b*x*(1-x)+c*x*x)/((hi-lo)*(1+b+c))
 return sig/bg
def fit(x):
 a,b=0.,1.
 for i in range(60):
  mid=(a+b)*.5
  if np.sum((x-1)/(1+mid*(x-1)))>0:a=mid
  else:b=mid
 return mid*len(x)
with open('shared.csv','w')as f:
 w=csv.writer(f);w.writerow(['template','jet','n','yield'])
 a=np.genfromtxt('b.csv',delimiter=',',names=True)
 a=a[(a['pt']>5)&(a['pt']<6)]
 for low in ['5','4']:
  ref=next(x for x in fits if x['low']==low and x['high']==str(int(low)+1)and x['jet']=='gt5'and x['species']=='b')
  for j,label in enumerate(jets):
   t=a[np.searchsorted([7,10,15,20],a['jet'])==j]
   w.writerow([low,label,len(t),fit(weight(t['mass'],ref))])
