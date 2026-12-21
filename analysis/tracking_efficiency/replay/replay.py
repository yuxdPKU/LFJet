#!/usr/bin/env python3
from pathlib import Path as P
import hashlib,os,sys,time,shutil,json
here=P(__file__).resolve().parent
project=here.parents[2]
sample,segment,n,mode=sys.argv[1:]
assert sample in ['Jet12GeV','Jet20GeV','Jet5GeV'] and mode in ['nominal','triggered']
assert 0<int(n)<=1000 and 0<=int(segment)<10000
sys.path.insert(0,str(here.parent))
from run28_inputs import BASE, PRODUCTION_MACRO, segment_record
store=BASE/sample
tag='final_20261215'
_,stamp=segment_record(store,int(segment))
assert f'{int(segment):06d}' in (store/'merge'/tag/'segment_list.txt').read_text().splitlines()
assert stamp['code_digest']=='6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e'
for k,v in stamp['code_sha256'].items():
 f=(project if k.startswith('macro/') else P('/sphenix/u/xyu3/install'))/k
 if k=='macro/Fun4All_LF_jet_sim.C':f=PRODUCTION_MACRO
 assert hashlib.sha256(f.read_bytes()).hexdigest()==v,f
stage=project/'analysis/out/MC/run28_controls/replay'/(sample+'_'+str(segment)+'_'+mode+'_'+str(time.time_ns()))
stage.mkdir(parents=True);os.chdir(stage)
print('STAGE',stage,flush=True)
for k,path in stamp['inputs'].items():
 assert P(path).is_file(),path
 P(k+'.list').write_text(path+'\n')
P('reference.json').write_text(json.dumps(stamp,sort_keys=True,indent=2)+'\n')
shutil.copy2(project/'macro/KFParticle_selections.C','.')
shutil.copy2(here/'ReplayProbe.h','.')
shutil.copy2(here/'replay.py','.')
text=PRODUCTION_MACRO.read_text()
assert text.count('save_mc_tracking_info();')==1
text=text.replace('#include "KFParticle_selections.C"','#include "KFParticle_selections.C"\n#include "ReplayProbe.h"').replace('save_mc_tracking_info();','save_mc_tracking_info();\n      se->registerSubsystem(new ReplayProbe());')
if mode=='triggered':
 assert text.count('TRACKING::streaming_mode = true;')==1
 text=text.replace('TRACKING::streaming_mode = true;','TRACKING::streaming_mode = false;')
P('Fun4All_LF_jet_sim.C').write_text(text)
args='Fun4All_LF_jet_sim.C('+str(int(n))+',"g4.list","calo.list","truth.list","mbd.list","./out",0)'
shell="""set -eo pipefail
ulimit -c 0
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
echo "$OFFLINE_MAIN" > release.txt
exec root -n -l -b -q "$1" > run.log 2>&1"""
os.execvp('bash',['bash','-c',shell,'lfjet_replay',args])
