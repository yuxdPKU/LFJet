from pathlib import Path as P
import os,sys,time,json,shutil,tempfile,hashlib,subprocess as sp,base64,zlib,csv
a=P('/sphenix/user/xyu3/LFJet/analysis')
p=P(__file__).resolve().parent
d=a/'out/MC/run28_controls'/sys.argv[1]
source=P(os.environ['LFJET_RUN28_SNAPSHOT'])/'source'
sys.path.insert(0,str(p.parent))
from run28_inputs import BASE, frozen_reader_input
complete=[]; payloads=[]
for arm in ('old','new'):
 log=(d/arm/'run.log').read_text(errors='replace')
 assert 'PHRandomSeed: using fixed seed 314159' in log and 'ACTUAL '+str(int(arm=='old'))+' 1 -65 0.00755 MDC2 28' in log
 ev=list(csv.DictReader((d/arm/'events.csv').open()))
 valid=('CHECKDONE 0 210 210' in log and len(ev)==210)
 complete.append(len(ev)-int(not valid))
 payloads.append(sorted(x for x in log.splitlines() if x.startswith('domain: ')))
 print('arm',arm,len(ev),[z[:220] for z in log.splitlines() if z.startswith(('ACTUAL','CHECKDONE','PHRandomSeed: using fixed seed'))],flush=True)
 if sys.argv[2]=='full':assert valid
if sys.argv[2]=='full':
 assert payloads[0]==payloads[1] and len(payloads[0])>0
 print("CDB",len(payloads[0]),"payloads agree")
n=min(complete)
assert 0<n<=210
w=d/('review_'+str(n)+'_'+str(time.time_ns()));w.mkdir()
setup='source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null && source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null && '
with tempfile.TemporaryDirectory(dir=w) as t:
 t=P(t)
 orig=frozen_reader_input(BASE/"Jet20GeV",0,t)
 for arm in ('old','new'):
  (t/arm).mkdir()
  for k in ('events','tracks','links'):
   with (d/arm/(k+'.csv')).open() as raw,(t/arm/(k+'.csv')).open('w') as o:
    for idx,line in enumerate(raw):
      if not idx or (line.endswith('\n') and int(line.split(',')[0])<=n):o.write(line)
 binary=t/'config_summary'
 cmd=setup+'exec c++ -std=c++17 -O2 -Wall -Wextra -I"$1" $(root-config --cflags) "$2" "$1/mc/reader.cc" $(root-config --libs) -o "$3"'
 sp.run(['bash','-c',cmd,'config',source,p/'compare_config.cc',binary],check=True,cwd=t)
 sp.run(['bash','-c',setup+'exec "$@"','config',binary,orig,t,w/'csv',str(n)]+([d] if sys.argv[2]=='full' else []),check=True,cwd=t)
zsrc=a.parent.parent/'MyFork/coresoftware/offline/packages/trackreco'
for f in sorted(zsrc.glob('*Acts*Fit*.cc')):
 for i,line in enumerate(f.read_text(errors='replace').splitlines()):
  if 'set_z(' in line or 'perigee' in line.lower() or 'set_position' in line or 'fillSvtx' in line:
   print('z',f.name,i+1,line.strip()[:160])
print('RESULTS',w/'csv')
for fn in ['event_summary.csv','efficiency.csv','track_absz.csv','paired_events.csv','paired_mothers.csv']:
 x=w/'csv'/fn
 print('FILE',fn,base64.b64encode(zlib.compress(x.read_bytes())).decode())
for arm in ['old','new']:
 pth=d/arm/'tracks.csv'
 data=''.join(r for j,r in enumerate(pth.read_text().splitlines(True)) if j==0 or (r.endswith('\n') and int(r.split(',')[0])<=n))
 print('FILE',arm+'_tracks.csv',base64.b64encode(zlib.compress(data.encode())).decode())

