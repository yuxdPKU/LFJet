from pathlib import Path as P
import csv,json,shutil,collections,os
os.umask(0o077)
d=P('out/highPt79516')
source=P('pilot2k')
old=P((source/'run_path.txt').read_text().strip())
rows=list(csv.DictReader((d/'candidates.csv').open()))
keys={r['event']:r for p in d.glob('subset*/keys_*/inputs.csv') for r in csv.DictReader(p.open())}
assert len(keys)==3500 and all(v['verified']=='1' for v in keys.values())
for h in rows:h.update(keys[h['event']])
for i,(j,pt) in enumerate([(0,7),(1,7),(0,6),(1,6)]):
 code=P('high79516_'+str(i));code.mkdir()
 r=old.parent/('shortHigh79516_'+str(i));r.mkdir()
 (code/'run_path.txt').write_text(str(r))
 for f in ('common','frozen'):shutil.copytree(old/f,r/f)
 groups=collections.defaultdict(list)
 for h in rows:
  if int(h['gt10'])==j and int(h['truth_bin'])==pt:groups[h['segment']].append(h)
 bags=[[]for _ in range(25)]
 for a in sorted(groups.values(),key=len,reverse=True):min(bags,key=len).extend(sorted(a,key=lambda h:int(h['raw_entry'])))
 assert all(len(g)==35 for g in bags)
 with (r/'manifest.csv').open('x')as f:
  wr=csv.DictWriter(f,list(rows[0])+['batch','slot']);wr.writeheader()
  for batch,g in enumerate(bags):
   for slot,h in enumerate(g):wr.writerow(dict(h,batch=batch,slot=slot))
 n=len(groups);nt=6 if i else 9
 for name in ('vertex','launch','long_launch','study','sample','produce','check_truth','audit'):
  s=(source/(name+'.py')).read_text()
  if name=='vertex':
   s=s.replace("cases=w/'out/pool_2k_79516_ifgtykxi/plan2k_xy8pg56e/hosts.csv'","cases=P((base/'run_path.txt').read_text().strip())/'manifest.csv'").replace('set -e\nroot.exe','set -e\nexport ROOT_INCLUDE_PATH="{d}/frozen/include:$ROOT_INCLUDE_PATH"\nexport LD_LIBRARY_PATH="{d}/frozen/lib:$LD_LIBRARY_PATH"\nroot.exe')
  if name=='sample':
   s=s.replace('795162000+index',str(795170000+i*100)+'+index').replace('79518000+index',str(79610000+i*1000)+'+index').replace('order=[int(h','order=[int(h')
   if i:s=s.replace("('KS',310,.497611,2.6844),","")
  if name in ['vertex','study','sample','produce','check_truth','audit']:
   for k,v in [('==869',f'=={n}'),('==2000','==875'),('==50','==35'),(' -eq 50',' -eq 35'),('sim1_v2l.C(50','sim1_v2l.C(35'),('!=50','!=35'),('range(40)','range(25)'),('==360',f'=={nt*25}'),('==450',f'=={nt*35}'),('==900',f'=={nt*70}'),('==18000',f'=={875*nt}'),('==144',f'=={nt}'),('=={125}','=={875}'),('len(results)==9',f'len(results)=={nt}')]:s=s.replace(k,v)
  else:s=s.replace('4500MB','4096MB')
  compile(s,name,'exec');(code/(name+'.py')).write_text(s)
 print(i,r,n,nt)

