#!/usr/bin/env python3
"""Orchestrate the existing LFJet C++ diagnostics under a process supervisor."""
from pathlib import Path as P
import base64,contextlib,csv,datetime,hashlib,io,json,math,os,shutil,socket,subprocess as sp,sys,tempfile,zipfile
A=P('/sphenix/user/xyu3/LFJet/analysis')
T='final_20261215'
S=A/'tracking_efficiency'
F=P(os.environ['LFJET_RUN28_SNAPSHOT'])
D=F/'tracking_efficiency'
C=A/'out/MC/run28_controls/Jet12GeV_000000_20261215'
B=P('/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28')
CAPTURE=A/'out/MC/preliminary_20261215/eta11/tracking_efficiency'
EXPOSURE={'MB':20000000,'Jet5GeV':10000000,'Jet8GeV':10000000,'Jet12GeV':10000000,'Jet20GeV':10000000}
REPLAY={'nominal69':'Jet12GeV_0_nominal_1797331776358134504/check_1797332863791002286',
        'global9':'Jet12GeV_0_triggered_1797332417461109811/check_1797332872305460754'}
ARMS={'nominal':('pairA',34),'finder':('pairA',18),'nonstream':('pairB',16),'sampa':('pairB',14)}
def check(x,why):
 if not x:raise RuntimeError(str(why))
def when():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(path):
 digest=hashlib.sha256()
 with path.open('rb') as stream:
  for piece in iter(lambda:stream.read(1048576),b''):digest.update(piece)
 return digest.hexdigest()
def read(path):
 with path.open(newline='') as f:return list(csv.DictReader(f))
def save(path,obj):
 with path.open('x') as f:json.dump(obj,f,indent=2,sort_keys=True);f.write('\n')
def tree(folder):
 hits={}
 for p in sorted(folder.rglob('*')):
  check(not p.is_symlink(),p)
  if p.is_file(): hits[str(p.relative_to(folder))]=sha(p)
 return hits
@contextlib.contextmanager
def slot(root,name):
 # Atomic directory creation also excludes simultaneous launches across GPFS clients.
 root.mkdir(parents=True,exist_ok=True)
 lock=root/('.'+name+'.lockdir')
 try:lock.mkdir()
 except FileExistsError:raise RuntimeError('Busy or interrupted lock '+str(lock)+'; verify the recorded owner before retrying')
 info=lock/'owner.json'
 try:
  save(info,{'start':when(),'host':socket.gethostname(),'pid':os.getpid(),'mode':name})
  yield
 finally:
  if info.exists():info.unlink()
  lock.rmdir()
def publish(src,target):
 check(not target.exists() and not target.is_symlink(),target)
 src.rename(target)
def verifytree(root,marker):
 expected=json.loads((root/marker).read_text())['files']
 for f,h in expected.items():check(sha(root/f)==h,root/f)
 return len(expected)
def check_controls(root):
 hits=read(root/'timing/hit_z.csv')
 check(len(hits)==1000 and len({x['event']for x in hits})==1000 and all(int(x['tpc'])>0 for x in hits),'input hit coverage')
 check(sum(abs(float(r['z']))>=20 for r in hits)==749,'far event count')
 data={}
 for label,rp in REPLAY.items():
  p=root/'replay'/rp
  j=read(p/'joined.csv');r=read(p/'compared.csv')
  n,m=(69,364) if label=='nominal69' else (9,48)
  check(len(j)==n and len(r)==m and len({(x['event'],x['tid'])for x in r})==m,label)
  check([int(x['event']) for x in j]==list(range(1,n+1)),label)
  if label=='nominal69':
   check(sum(abs(float(x['z']))>=20 and int(x['tracks'])==0 and int(x['tpc_seeds'])==0 for x in j)==48,'large-z')
   check(sum(bool(int(x['ntracks']))==bool(int(x['original_link'])) for x in r)==362,'link validation')
  check(all(float(x['fit_max'])==float(x['link_max']) for x in r),'cluster contributions')
 for arm,(pair,n) in ARMS.items():
  rows=read(root/'timing'/pair/arm/'timing.csv')
  check(len(rows)>=n and all(None not in r and None not in r.values() for r in rows[:n]),arm)
  data[arm]=rows[:14]
  check([int(x['event']) for x in data[arm]]==list(range(1,15)),arm)
 for arm,rows in data.items():
  for x,y in zip(data['nominal'],rows):
   check(all(x[k]==y[k]for k in ('event','truth_z','si','v0_daughters')),arm)
  got=(sum(int(x['tracks'])==0 for x in rows),*[sum(int(x[k]) for x in rows)for k in ['tpc','combined','tracks','v0_daughters','linked','weight_gt15']])
  check(got==((9,103,141,102,86,7,7) if arm in ('nominal','sampa') else (0,364,404,319,86,18,17)),(arm,got))
 check(len([x for x in read(root/'timing/paired_summary.csv') if x['prefix']=='14' and x['region']=='all'])==4,'paired table')
 return data
def copy_control():
 with slot(C.parent,'copy_run28_controls'):
  if C.exists():verifytree(C,'controls.json');check_controls(C);print('VERIFIED',C);return
  w=P(tempfile.mkdtemp(dir=C.parent,prefix='.control-'))
  for name in ['timing','replay']:
   r=CAPTURE/name;check(r.is_dir(),r)
   for f in sorted(r.rglob('*')):
    check(not f.is_symlink(),f)
    # Preserve event CSVs, logs, exact source and configuration. Partial ROOT outputs are never used.
    if not f.is_file() or f.suffix=='.root':continue
    if name=='replay' and any(x.startswith('check_') for x in f.relative_to(r).parts):
     if not any(str(f.relative_to(r)).startswith(t+'/')for t in REPLAY.values()):continue
    target=w/f.relative_to(CAPTURE);target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(f,target);check(sha(f)==sha(target),f)
  data=check_controls(w)
  with (w/'paired14.csv').open('x',newline='') as f:
   wr=csv.DictWriter(f,fieldnames=['arm',*data['nominal'][0].keys()]);wr.writeheader()
   for a,rows in data.items():wr.writerows(dict(arm=a,**r)for r in rows)
  save(w/'controls.json',{'purpose':'Independent Jet12 segment 0 control. No new production or simulation. Use the validated CSV rows only. The triggered-labelled 9-event replay switches streaming globally. The timing finder arm alone changes just the finder.', 'created':when(),'source':str(CAPTURE),'files':tree(w),'replay':REPLAY,'paired_events':14})
  publish(w,C);verifytree(C,'controls.json');print('COPIED AND VERIFIED',C)
def command(args,cwd,log=None,env=None):
 print(when(),*map(str,args),flush=True)
 if log:
  with log.open('w') as f:
   x=sp.run(list(map(str,args)),cwd=cwd,env=env,stdout=f,stderr=sp.STDOUT)
  if x.returncode:print(log.read_text(errors='replace')[-2200:],flush=True)
  x.check_returncode()
 else:sp.run(list(map(str,args)),cwd=cwd,env=env,check=True)
def setup():
 import shlex
 flags=shlex.split(sp.check_output(['root-config','--cflags','--libs'],text=True,timeout=20))
 return flags
def weights():
 w=F/'tables/weights.csv'
 d=[r for r in read(w)if r['fold']=='all']
 check(len(d)==5 and {r['sample']:int(r['events'])for r in d}==EXPOSURE,'Need the five final input exposures, not a preliminary table')
 check(all(r['nominal']==('0' if r['sample']=='Jet8GeV' else '1') and math.isclose(float(r['weight_pb']),float(r['sigma_pb'])/int(r['events']),rel_tol=1e-10) for r in d),'invalid normalization')
 return w
PROGRAMS=['exposure','scan_tracking','test_tracking','verify_tracking','tracking_summary','combine_tracking','plot_tracking_batch','event_vertex/scan_vertex','event_vertex/vertex_summary','event_links/scan_accepted','event_links/scan_events','event_links/summarize_events']
def evidence():
 prod=[]
 for k in sorted([x+'.cc'for x in PROGRAMS]+['pair_diagnostics.h','plot_tracking_diagnostics.C','event_links/event_rows.h']):prod.append(S/k)
 for sub in ['mc','include','tracking_efficiency','selection_efficiency','matching','feed_down','geometric_acceptance']:
  prod.extend(sorted((F/'source'/sub).glob('*.h')))
 for f in [F/'source/mc/analysis.h',F/'source/mc/manifest.h',F/'source/include/lfjet_csv.h']:check(f in prod, f)
 return {str(f):sha(f)for f in prod}
K=D/'final_tracking'
def prepare():
 with slot(K,'build'):
  b=K/'bin'
  refs=evidence()
  if b.exists():built();return
  w=P(tempfile.mkdtemp(dir=K,prefix='.build-'))
  flags=setup()
  for k in PROGRAMS:
   exe=k.split('/')[-1]
   src=S/(k+'.cc')
   if k=='verify_tracking':
    # Frozen production can use the aggregate name nominal as well as preview.
    txt=src.read_text().replace('if (s=="preview")','if (s=="nominal")')
    src=w/'verify_tracking.cc';src.write_text(txt)
   command(['c++','-O2','-Wall','-Wextra','-std=c++17','-I'+str(F/'source'),src,*flags,'-o',w/exe],w,w/(exe+'.log'))
  command([w/'test_tracking'],w)
  check(refs==evidence(),'sources changed while building')
  save(w/'build.json',dict(created=when(),inputs=refs,files=tree(w)))
  publish(w,b);built()
def built():
 b=K/'bin';m=json.loads((b/'build.json').read_text());check(m['inputs']==evidence(),'Source versions changed')
 verifytree(b,'build.json')
 return sha(b/'build.json')
def scan(name):
 check(name in EXPOSURE,name)
 manifest=F/'sample_weights.csv';cfg=F/'source/mc/run28.tsv'
 frozen=read(manifest);meta={r['sample']:r for r in frozen}
 check(len(meta)==5 and {n:int(r['merged_events'])for n,r in meta.items()}==EXPOSURE,'wrong freeze')
 rows=[r.split() for r in cfg.read_text().splitlines() if r.strip() and not r.lstrip().startswith('#')]
 check(len(rows)==5 and {x[0]for x in rows}==set(meta),'configuration')
 with slot(K/'scans',name):
  info={'weights':sha(manifest),'cfg':sha(cfg),'build':built(),'tag':T,'sample':name}
  match=B/name/'match'/(T+'_eta11')
  merge=B/name/'merge'/T
  nodes=[merge/f'all_{x}_28.root'for x in ('mctruth','mc_track_match')]+sorted(match.glob('matched_??????_??????.root'))
  check(len(nodes)==EXPOSURE[name]//500000+2,('expected 500-segment blocks',name,len(nodes)))
  def identity():
   return {str(x):[x.stat().st_size,x.stat().st_mtime_ns] for x in nodes}
  info['inputs']=identity()
  d=K/'scans'/name
  if d.exists():
   check(json.loads((d/'scan.json').read_text())['identity']==info,d);verifytree(d,'scan.json');print('VERIFIED SAMPLE',name);return
  stage=P(tempfile.mkdtemp(dir=d.parent,prefix='.'+name+'-'))
  # The per-sample scan reads the frozen manifest for every denominator.
  # 'kept' is measured directly for this sample only; none of the other
  # four kept fields enters these single-sample programs.
  w=stage/'tables/weights.csv';w.parent.mkdir()
  with w.open('x',newline='') as stream:
   writer=csv.writer(stream,lineterminator='\n')
   writer.writerow(['sample','fold','events','kept','sigma_pb','weight_pb','low','high','nominal'])
   for n,sigma,lo,hi,cap,nominal in rows:
    cross=float(sigma);weight=cross/EXPOSURE[n]
    check(cross==float(meta[n]['cross_section_pb']) and nominal==meta[n]['nominal'] and math.isclose(weight,float(meta[n]['final_weight_pb']),rel_tol=1e-12),'mismatched frozen weight')
    kept=-1
    if n==name:
     cmd=[K/'bin/exposure',match,n,str(EXPOSURE[n]//1000),lo,hi]
     a,b=sp.check_output(list(map(str,cmd)),text=True).strip().split()
     check(int(a)==EXPOSURE[n] and int(b)>0,'exposure mismatch');kept=int(b)
    writer.writerow([n,'all',EXPOSURE[n],kept,sigma,format(weight,'.17g'),lo,hi,nominal])
  env=dict(os.environ,LFJET_EVENT_SNAP=str(stage))
  for job in ['scan_tracking','scan_vertex','scan_events','scan_accepted']:
   if job in ['scan_tracking','scan_vertex']:
    args=[B,T,name,w,stage/job]
   else:
    (stage/job).mkdir()
    args=[B,T,stage/job,name]
   command([K/'bin'/job,*args],stage,stage/(job+'.log'),env)
   if job in ['scan_events','scan_accepted']:(stage/job/'done').write_text(when()+'\n')
  check(info['inputs']==identity() and sha(manifest)==info['weights'] and sha(cfg)==info['cfg'] and built()==info['build'],'Input changes during scan')
  save(stage/'scan.json',dict(finished=when(),identity=info,files=tree(stage)))
  publish(stage,d)
  print('COMPLETED SAMPLE',name,when(),flush=True)
def combine():
 with slot(K,'aggregate'):
  b=K/'bin';w=weights(); ref=F/'tables/bins.csv'
  check(ref.is_file(),'Full MC bins are not available')
  for s in EXPOSURE:
   d=K/'scans'/s
   check(d.is_dir(),d)
   scan(s)
   measured=next(r for r in read(d/'tables/weights.csv') if r['sample']==s)
   official=next(r for r in read(w) if r['sample']==s and r['fold']=='all')
   for k in ['events','kept','low','high','weight_pb','sigma_pb','nominal']:
    check(math.isclose(float(measured[k]),float(official[k]),rel_tol=1.e-10),('weight mismatch',s,k))
  if (D/'tracking_complete.json').is_file():verify();return
  wdir=P(tempfile.mkdtemp(dir=K,prefix='.aggregate-'))
  # Use the expected snapshot layout in an isolated, small staging directory.
  tables=wdir/'tables';tables.mkdir()
  for f in [w,ref]:shutil.copy2(f,tables/f.name)
  t=wdir/'tracking_efficiency';o=t/'diagnostics';v=o/'event_vertex';e=t/'event_links'
  for f in [v,e,o/'parts',e/'summary']:f.mkdir(parents=True,exist_ok=True)
  for s in EXPOSURE:
   src=K/'scans'/s
   for job,dest in [('scan_tracking',o/'parts'/s),('scan_vertex',v/s),('scan_events',e/('scan_events.'+s)),('scan_accepted',e/('scan_accepted.'+s))]:
    shutil.copytree(src/job,dest)
  command([b/'combine_tracking',T,w,o/'parts',o],o)
  command([b/'verify_tracking',o/'diagnostics.csv',ref],o,o/'verification.log')
  command([b/'tracking_summary',o],o)
  command([b/'vertex_summary',wdir],o,v/'checks.log')
  command([b/'summarize_events',e,e/'summary',wdir],o,e/'summary/validation.log')
  command([b/'plot_tracking_batch',o],o,o/'plot.log')
  for file,expected in [(o/'verification.log','PASS: 2457 nominal rows and 2457 threshold=15 rows'),(v/'checks.log','PASS 1323'),(e/'summary/validation.log','Verified rows A, none and M: 420')]:
   check(expected in file.read_text(),file);print(file.read_text().splitlines()[0])
  check(all(len(list((o/'plots').rglob('*.'+ext)))==90 for ext in ['png','pdf']),'Missing plot groups')
  (o/'complete_utc.txt').write_text(when()+'\n')
  check(sha(w)==sha(tables/w.name) and sha(ref)==sha(tables/ref.name),'MC tables changed')
  check(all(not (D/k).exists()for k in ['diagnostics','event_links']),'Existing results must be verified before publication')
  info={'tag':T,'files':tree(t),'completed':when(),'weights':sha(w),'bins':sha(ref),'build':built()}
  save(t/'tracking_complete.json',info)
  publish(o,D/'diagnostics')
  try:
   publish(e,D/'event_links')
   try:publish(t/'tracking_complete.json',D/'tracking_complete.json')
   except BaseException:(D/'event_links').rename(e);raise
  except BaseException:(D/'diagnostics').rename(o);raise
  verify()
def verify():
 h=json.loads((D/'tracking_complete.json').read_text())
 check(h['tag']==T and h['weights']==sha(weights()) and h['bins']==sha(F/'tables/bins.csv') and built()==h['build'],'Changed results provenance')
 print('VERIFIED',verifytree(D,'tracking_complete.json'),'artifacts',D)
def packet():
 verify();verifytree(C,'controls.json');check_controls(C)
 d=D/'diagnostics';e=D/'event_links/summary'
 def subset(p,gate):
  out=io.StringIO()
  with p.open() as f:
   it=csv.DictReader(f);wr=csv.DictWriter(out,it.fieldnames);wr.writeheader()
   for r in it:
    if gate(r):wr.writerow(r)
  return out.getvalue()
 def jc(r):return r['region']=='JC' and r['jet'] in ('pt5_inf','pt10_inf')
 def pv(r):return r['bin']in ('0','-1') and r['sample']in ('weighted','raw') and r['region']in ('Inclusive','JC') and (r['axis']in ('z5','abs_z10','other','jet_entry') or (r['species']=='Lambda' and r['jet']=='pt5_inf' and r['region']=='JC'))
 b=io.BytesIO()
 with zipfile.ZipFile(b,'w',compression=zipfile.ZIP_DEFLATED) as z:
  for name in ['event_periodicity.csv','companion_summary.csv','segment_check.csv']:z.write(e/name,name)
  z.writestr('JC_pair_summary.csv',subset(d/'pair_summary.csv',jc))
  z.writestr('JC_kinematics_bin0.csv',subset(d/'kinematics.csv',lambda r:jc(r) and r['bin']=='0'))
  z.writestr('JC_thresholds.csv',subset(d/'diagnostics.csv',lambda r:jc(r) and r['axis']=='threshold'))
  z.writestr('pvz.csv',subset(d/'event_vertex/vertex_summary.csv',pv))
  for name in ['lambda_low_pt.csv','verification.log']:z.write(d/name,name)
  for f in [C/'paired14.csv',C/'timing/paired_summary.csv',C/'timing/hit_z.csv']:z.write(f,f.name)
  for label,path in REPLAY.items():
   for n in ['joined.csv','compared.csv']:z.write(C/'replay'/path/n,label+'_'+n)
  z.writestr('tracking_provenance.json',json.dumps({'snapshot':T,'exposure':EXPOSURE,'frozen_inputs':sha(D/'tracking_complete.json'),'controls':sha(C/'controls.json'),'source':'separate Jet12GeV segment 000000 control, original paired sample'},indent=2))
 print('TRACKING_START');print(base64.b64encode(b.getvalue()).decode());print('TRACKING_END')
def main():
 op=sys.argv[1]
 if op=='control':copy_control()
 elif op=='prepare':prepare()
 elif op=='scan':
  check(len(sys.argv)>2,'provide one or more samples')
  for s in sys.argv[2:]:scan(s)
 elif op=='combine':combine()
 elif op=='verify':verify();verifytree(C,'controls.json');check_controls(C)
 elif op=='packet':packet()
 elif op=='all':
  copy_control();prepare()
  for s in EXPOSURE:scan(s)
  combine()
 else:raise ValueError(op)
if __name__=='__main__':main()
