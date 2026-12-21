"""Verify block SHA-256s, then freeze each sample and publish a manifest atomically."""
from collect07 import *
import sys,csv,math
def publish(scope):
 end={'wave1':5000,'full':10000}[scope]
 root=O/scope
 with tempfile.TemporaryDirectory(dir=O,prefix='.sums-')as td:
  draft=P(td)
  with (draft/'segments.csv').open('w')as out,(draft/'manifest.list').open('w')as listing:
   out.write("sample,segment,events,lumi_pb_inverse,processed_cross_section_pb\n")
   for s in samples:
    for i in range(0,end,50):
     name=f'{s}_{i:06d}_'
     found=list(B.glob(name+'*.tsv'))
     if len(found)!=1:raise RuntimeError(f'Missing or ambiguous {s} {i}')
     b=found[0];raw=b.read_bytes()
     if sha(raw)!=b.stem[len(name):]:raise RuntimeError('checksum '+str(b))
     check(raw,s,i)
     print(str(b),file=listing)
     for row in raw.decode().splitlines():
      print(','.join(row.split()[:5]),file=out)
  with (draft/'segments.csv').open()as f: rows=list(csv.DictReader(f))
  assert len(rows)==4*end
  with (draft/'weights.csv').open('w')as f:
   print('sample,arm,segments,events,lumi_pb_inverse,processed_cross_section_pb,weight_pb_per_event',file=f)
   for s in samples:
    ss=[q for q in rows if q['sample']==s]
    assert [int(q['segment']) for q in ss]==list(range(end))
    for arm in ['all','train','test']:
     sa=[q for q in ss if arm=='all' or int(q['segment'])%2==int(arm=='test')]
     nn=sum(int(q['events']) for q in sa)
     lum=math.fsum(float(q['lumi_pb_inverse']) for q in sa)
     print(','.join(map(str,(s,arm,len(sa),nn,lum,nn/lum,1/lum))),file=f)
  print('WEIGHTS',scope,(draft/'weights.csv').read_text(),flush=True)
  (draft/'checked.sha256').write_text(''.join(sha(f.read_bytes())+'  '+f.name+'\n'for f in sorted(draft.iterdir())))
  if root.exists():
   for f in draft.iterdir():assert (root/f.name).read_bytes()==f.read_bytes(),root
   return
  os.rename(draft,root)
if __name__=='__main__':publish(sys.argv[1])