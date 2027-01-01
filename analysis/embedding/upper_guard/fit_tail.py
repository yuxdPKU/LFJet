import csv,numpy as np
from roofit import fit
jets=['5_7','7_10','10_15','15_20','gt20','gt5']
with open('tail_fits.csv','w') as f:
 w=csv.writer(f);w.writerow('jet species low high n yield se mean sigma b1 b2 bg status cov edm'.split())
 for s,tag in enumerate(['k','b']):
  rows=np.genfromtxt(tag+'.csv',delimiter=',',names=True)
  ix=np.searchsorted([7,10,15,20],rows['jet'])
  for j,k in enumerate(jets):
   for l,h in [(4,5),(5,6),(6,1000),(5,1000)]:
    sel=((ix==j)|(j==5))&(rows['pt']>l)&(rows['pt']<h)
    m=rows['mass'][sel]
    result=fit(s,m)
    w.writerow([k,tag,l,h,*result])
