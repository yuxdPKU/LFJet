"""Trace losses after silicon matching. The straight-line DCA proxy is not a fitted DCA."""
import os,sys,tarfile,json,ast,tempfile,csv,io,gzip,math,collections
from pathlib import Path as P
import ROOT as R
R.gROOT.SetBatch(1);R.gErrorIgnoreLevel=R.kError
base=P(sys.argv[1])
os.umask(0o077)
def rows(f):return list(csv.DictReader(f.open()))
data=io.StringIO();w=csv.writer(data)
w.writerow('run event task ptbin pt dr Lxy projected_dca minpt opening tpc20 saved selected window'.split())
with tempfile.TemporaryDirectory() as td:
 temp=P(td)/'tmp.root'
 for u in (base/'units1.txt').read_text().splitlines():
  unit=base/'units'/u
  records=rows(unit/'responses.csv')
  with tarfile.open(unit/'A.tar')as a,tarfile.open(unit/'B.tar')as b:
   for tag in ['KS_JC','L_JC','AL_JC']:
    keep=[x for x in records if x['task']==tag and x['control']=='0' and x['S']=='1']
    if not keep:continue
    info=[list(map(float,l.split()))for l in a.extractfile('b00/'+tag+'/truth.txt').read().splitlines()]
    paths=[v for v in b.getnames()if v.split('/')[0].split('_',2)[-1]==tag]
    tr={(int(r['event']),int(r['id'])):r for r in csv.DictReader(io.TextIOWrapper(b.extractfile(next(v for v in paths if v.endswith('/tracks.csv')))))}
    fs=[v for v in paths if ('/pipi_reco/output'if tag=='KS_JC'else'/ppi_reco/output')in v and v.endswith('.root')]
    assert len(fs)<=1
    pairs=collections.defaultdict(list)
    if fs:
     temp.write_bytes(b.extractfile(fs[0]).read());f=R.TFile.Open(str(temp))
     t=f.Get('DecayTree')
     if t:
      t.SetBranchStatus('*',0)
      mn='K_S0_mass'if tag=='KS_JC'else'Lambda0_mass'
      for k in ['eventNumber','track_1_track_ID','track_2_track_ID',mn]:t.SetBranchStatus(k,1)
      for c in t:
       ids=tuple(sorted(int(t.GetBranch('track_'+i+'_track_ID').GetListOfLeaves().At(0).GetValue()) for i in '12'))
       pairs[int(c.eventNumber),ids].append(float(getattr(c,mn)))
     f.Close()
    for row in keep:
     i=int(row['slot']);e=int(row['event']);z=info[i]
     assert abs(z[13]-float(row['Lxy']))<1e-6
     setids=[(x,y)for x,y in ast.literal_eval(row['ids']) if all(min(int(tr[e,k]['mvtx']),int(tr[e,k]['intt']))>0 for k in [x,y])]
     assert setids
     passed=any(min(int(tr[e,k]['tpc'])for k in p)>=20 for p in setids)
     saved=any(pairs[e,tuple(sorted(p))]for p in setids)
     px=z[16]+z[20];py=z[17]+z[21];pt0=math.hypot(px,py);assert abs(pt0-float(row['pt']))<1e-5;dx=z[13]*px/pt0;dy=z[13]*py/pt0
     pts=[math.hypot(z[j],z[j+1])for j in [16,20]]
     dca=min(abs(dx*z[j+1]-dy*z[j])/pt for j,pt in zip([16,20],pts))
     phi=abs(math.remainder(math.atan2(z[17],z[16])-math.atan2(z[21],z[20]),2*math.pi))
     win=any((.4<m<.6 if tag=='KS_JC' else 1.09<m<1.14)for p in ast.literal_eval(row['selected'])for m in pairs[e,tuple(sorted(p))])
     w.writerow([row[k]for k in ['run','event','task','ptbin','pt','dr','Lxy']]+[dca,min(pts),phi,int(passed),int(saved),row['K'],int(win)])
with P(sys.argv[2]).open('xb') as out:out.write(gzip.compress(data.getvalue().encode()))
