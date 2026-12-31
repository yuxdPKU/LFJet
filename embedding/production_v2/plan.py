"""Freeze the stable per-cell allocation. The original pilot controls the eligible frame."""
import os,sys,json,hashlib,random,collections,csv,math,shutil
from pathlib import Path as P
from itertools import groupby
from collections import defaultdict,Counter
import mappings
here=P(__file__).resolve().parent
pilot=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/jc1280_20261231_v1')
root=P(os.environ['LFSTORE'])
os.umask(0o077)
def read(p):return list(csv.DictReader(p.open()))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,rows):
 tmp=p.with_suffix('.tmp')
 with tmp.open('w')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 tmp.replace(p)
def put(p,x):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(x,separators=(',',':')));t.replace(p)
def tasks(mask):
 return [s+'_'+['JC','PCp','PCm'][i//2] for i,c in enumerate('abcdef') if c in mask for s in (['KS'] if i%2==0 else ['L','AL'])]
def design():
 jets=['5-7','7-10','10-15','15-20']
 bins=['0.5-0.8','0.8-1.1','1.1-1.4','1.4-1.8','1.8-2.2','2.2-3','3-4','4-5']
 src=json.loads((here/'targets.conf').read_text())
 assert len(src)==96 and all(row[4]==row[5] for row in src)
 assert sha(pilot/'draw.csv')=='5517755f31d6b578a127c4b403ed07fe455972e06863477c3d9f4fca40c16cb4'
 pool=read(pilot/'pool.csv');runs=sorted(set(r['run']for r in pool));assert len(runs)==94
 exc=defaultdict(list);count=Counter();D={}
 for h in read(pilot/'draw.csv'):
  exc[h['run']].append(int(h['event']));count[h['run'],int(h['jetbin'])]+=1
 for r in runs:
  p=sorted([a for a in pool if a['run']==r],key=lambda x:int(x['jetbin']))
  D[r]=dict(entries=int(p[0]['entries']),excluded=exc[r],original=[int(t['N']) for t in p],strata=[])
 check=Counter();total=0;probs={}
 for j,key in enumerate(jets):
  bymask=defaultdict(list)
  for i,pt in enumerate(bins,1):
   numbers=[]
   for cone in ['JC','PC+','PC-']:
    row,=[a for a in src if a[:3]==[key,pt,cone]]
    numbers.extend(row[3:5])
   prev=0
   for end in sorted(set(numbers)):
    mask=''.join(c for c,x in zip('abcdef',numbers)if x>=end)
    bymask[mask].extend([str(i)+mask]*(end-prev))
    prev=end
  rng=random.Random(612310030+j)
  seq=[];names=list(bymask);rng.shuffle(names)
  for mask in names:
   rng.shuffle(bymask[mask]);seq.extend(bymask[mask])
  off=rng.randrange(len(seq));seq=seq[off:]+seq[:off];total+=len(seq)
  probs[j]=defaultdict(Counter)
  for code,n in Counter(seq).items():
   for t in tasks(code[1:]):
    probs[j][t][code[0]]=n/len(seq)+probs[j][t][code[0]]
    check[key,bins[int(code[0])-1],t]+=n
  pop=[D[r]['original'][j]-count[r,j]for r in runs]
  n=[len(seq)*v/sum(pop)for v in pop];N=[max(1,int(v))for v in n]
  while sum(N)<len(seq):N[max(range(94),key=lambda i:n[i]-N[i])]+=1
  while sum(N)>len(seq):N[max((i for i in range(94)if N[i]>1),key=lambda i:N[i]-n[i])]-=1
  idx=0;order=list(range(94));rng.shuffle(order)
  for h in order:
   r=runs[h];m=N[h];assert 0<m<=pop[h]
   D[r]['strata'].append(dict(bin=j,n=m,draw=rng.randrange(pop[h]),codes=seq[idx:idx+m]))
   idx+=m
  assert idx==len(seq)
 for j,b,c,k,l,a in src:
  for name,v in zip(['KS','L','AL'],[k,l,a]):assert check[j,b,name+'_'+c.replace('+','p').replace('-','m')]==v
 assert total==389056 and sum(check.values())==1555936
 return D,probs
def prepare():
 D,pr=design()
 put(here/'design.json',D);put(here/'prob.json',pr)
 print('DESIGN',len(D),sum(q['n']for a in D.values()for q in a['strata']))
def make_run(run):
 from staging import stripes
 import functools
 hs=root/'hosts'/run
 assert (hs/'selected.csv').is_file()
 data=read(hs/'selected.csv')
 pro=json.loads((here/'prob.json').read_text());groups=defaultdict(list)
 for r in data:groups[int(r['segment']),r['cohort'],int(r['jetbin'])].append(r)
 raw={s:mappings.raw_path(int(run),s)for s,_,_ in groups}
 lo=int(run)//100*100
 cal={s:P('/sphenix/lustre01/sphnxpro/production/run3pp/physics/pro001_pcdb001_v001/DST_CALOFITTING')/f'run_{lo:08d}_{lo+100:08d}'/f'DST_CALOFITTING_run3pp_pro001_pcdb001_v001-{int(run):08d}-{s//100:05d}.root' for s in raw}
 ost=stripes(sorted(set(raw.values())|set(cal.values())))
 @functools.lru_cache(None)
 def freeze(f):
  src=P(f);dst=root/'conditions'/src.name
  if not dst.exists():
   t=dst.with_suffix('.tmp'+run);shutil.copyfile(src,t);t.replace(dst)
  h=sha(src);assert sha(dst)==h
  return str(dst),h
 out=[];ix=0
 for (s,mask,j),v in sorted(groups.items()):
  cfg=mappings.resolve(int(run),s);cfg['hash']={}
  for k in ('si','tpc','map','dead'):
   dest,h=freeze(cfg[k]);cfg[k]=dest;cfg['hash'][dest]=h
  rawost=ost[raw[s]];calost=ost[cal[s]]
  slow=700 in (rawost,calost)
  names=tasks(mask)
  for pos in range(0,len(v),16 if slow else 32):
   batch=v[pos:pos+(16 if slow else 32)];n=len(batch)
   ix+=1;assert ix<100000
   uid='u'+run+f'{ix:05d}';i=(int(run)-79000)*10000+ix
   assert ix<10000
   unit=root/'units'/uid;unit.mkdir(exist_ok=True)
   assert not (unit/'A_prep.ok').exists()
   for a in batch:a['unit']=uid;a['psu']=run+'_'+str(s)
   cfg.update(tasks=names,cohort=mask,unit=uid,segment=s,run=int(run),seed=500000000+i,g4seed=600000000+10*i,stage='P2',prob=pro[str(j)],raw_ost=rawost,calo_ost=calost,calo=str(cal[s]))
   save(unit/'events.csv',batch);put(unit/'settings.json',cfg)
   out.append(dict(unit=uid,run=run,segment=s,n=n,mask=mask,raw_ost=rawost,calo_ost=calost,slow=int(slow),A=357+18*n+len(names)*(63+14*n),B=270+35*n))
 assert sum(x['n']for x in out)==len(data)
 save(hs/'units.csv',out)
 print('UNITS',run,len(out),sum(r['slow']for r in out))
def pack():
 D,_=design()
 assert json.loads((here/'design.json').read_text())==D
 bundles=[];tot=Counter();seen=set()
 for run,d in D.items():
  hs=root/'hosts'/run
  assert (hs/'H.ok').exists()
  rows=read(hs/'units.csv');c=Counter()
  for r in read(hs/'selected.csv'):
   key=(run,r['event']);assert key not in seen and int(key[1])not in d['excluded']
   seen.add(key);c[int(r['jetbin']),r['truth_bin']+r['cohort']]+=1
  assert c==Counter((j,v)for j,s in enumerate(d['strata'])for v in s['codes'])
  packs=[]
  for r in sorted(rows,key=lambda r:(-int(r['slow']),-int(r['A']))):
   a=float(r['A']);mask=r['mask'];slow=int(r['slow']);uid=r['unit']
   tot['hosts']+=int(r['n']);tot['inj']+=int(r['n'])*len(tasks(mask));tot['units']+=1
   if slow:tot['slow']+=1
   b=next((p for p in packs if not slow and not p['slow'] and p['a']+a<=9200),None)
   if b is None:
    b=dict(a=0,slow=slow,A=[],B=[]);packs.append(b)
   b['a']+=a;b['A'].append([uid,'prep'])
   for task in tasks(mask)+['DATA']:
    z=float(r['B'])
    bag=next((q for q in b['B']if q[0]+z<=9200),None)
    if bag is None:bag=[0,[]];b['B'].append(bag)
    bag[0]+=z;bag[1].append([uid,task])
  bundles.extend(packs)
 assert tot['hosts']==len(seen)==389056 and tot['inj']==1555936
 bundles.sort(key=lambda b:(-b['slow'],-b['a']-sum(z for z,t in b['B'])))
 jobs={}
 for j,p in enumerate(bundles):
  a=f'A{j:06d}';jobs[a]=dict(cost=p['a'],parts=p['A'],children=[],slow=p['slow'])
  for i,(cost,tasks_)in enumerate(p['B']):
   k=a.replace('A','B')+f'_{i:03d}';jobs[a]['children'].append(k);jobs[k]=dict(cost=cost,parts=tasks_,parent=a)
 for name,job in jobs.items():put(root/'bundles'/name,job)
 put(root/'jobs.json',jobs);tot['A']=len(bundles);tot['B']=len(jobs)-len(bundles)
 tot['slot_h']=sum(x['cost']for x in jobs.values())/3600
 tot['manifest']=sha(root/'jobs.json')
 print('VALIDATED',dict(tot));put(root/'verified.json',tot)
if __name__=='__main__':{'prepare':prepare,'pack':pack}[sys.argv[1]]()
