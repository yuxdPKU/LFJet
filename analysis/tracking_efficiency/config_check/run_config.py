from pathlib import Path as P
import hashlib,os,subprocess as sp,json,shutil,sys,time,socket,re
base=P('/sphenix/user/xyu3/LFJet')
mac=base/'macro'
dest=base/'analysis/out/MC/run28_controls'
here=P(__file__).resolve().parent
tag,branch,count=sys.argv[1:4]
assert re.fullmatch('[a-zA-Z0-9_]+',tag) and branch in ('old','new') and 1<=int(count)<=1000
stage=dest/tag/branch
stage.mkdir(parents=True)
sys.path.insert(0,str(here.parent))
from run28_inputs import BASE, segment_record
_,ref=segment_record(BASE/'Jet20GeV',0)
assert ref['code_digest']=='6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for name,digest in ref['code_sha256'].items():
 f=(base if name.startswith('macro/') else P('/sphenix/u/xyu3/install'))/name
 if name=='macro/Fun4All_LF_jet_sim.C':
  f=here/'original.C'
 assert sha(f)==digest,f
assert sha(mac/'Fun4All_LF_jet_sim.C')==sha(here/'new.C')
setup='source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null && source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null && '
newroot=P(sp.check_output(['bash','-c',setup+'printf "%s" "$OFFLINE_MAIN"'],text=True).strip())
assert newroot.name=='new.5',newroot
src=(here/('new.C' if branch=='new' else 'original.C')).read_text()
src=src.split('  // Process calo calib')[0]
src=src.replace('#include "KFParticle_selections.C"','#include "KFParticle_selections.C"\n#include "ConfigObserver.h"')
src=src.replace('  int data_or_mc = 1;', '  recoConsts::instance()->set_IntFlag("RANDOMSEED",314159);\n  int data_or_mc = 1;')
assert 'save_mc_tracking_info();' in src and 'RANDOMSEED' in src
src+="""
  std::cout<<"ACTUAL "<<TRACKING::streaming_mode<<" "<<TRACKING::polyseed<<" "<<G4TPC::sampa_tzero_bias<<" "<<G4TPC::tpc_drift_velocity_reco<<" "<<rc->get_StringFlag("CDB_GLOBALTAG")<<" "<<runnumber<<std::endl;
  se->registerSubsystem(new ConfigObserver());
  se->skip(nSkip);
  const int code=se->run(nEvents);
  const int total=se->EventCounter();
  se->End();
  CDBInterface::instance()->Print();
  std::cout<<"CHECKDONE "<<code<<" "<<total<<" "<<nEvents<<std::endl;
  gSystem->Exit(code||total!=nEvents?1:0);
}
#endif
"""
(stage/'Fun4All_LF_jet_sim.C').write_text(src)
shutil.copyfile(here/'ConfigObserver.h',stage/'ConfigObserver.h')
shutil.copyfile(mac/'KFParticle_selections.C',stage/'KFParticle_selections.C')
(stage/'production.json').write_text(json.dumps(ref,sort_keys=True,indent=2)+'\n')
args=[count]
for k in ('g4','calo','truth','mbd'):
 assert P(ref['inputs'][k]).is_file()
 name=k+'.list';(stage/name).write_text(ref['inputs'][k]+'\n');args.append(json.dumps(name))
args.extend([json.dumps(str(stage)+'/'),'0'])
expr='Fun4All_LF_jet_sim.C('+','.join(args)+')'
(stage/'meta.json').write_text(json.dumps({'run':28,'segment':0,'sample':'Jet20GeV','seed':314159,'n':int(count),'macro':sha(here/('new.C' if branch=='new' else 'original.C')),'observer':sha(here/'ConfigObserver.h'),'host':socket.gethostname(),'started':time.time(),'release':str(newroot)},indent=2))
print('Started',stage,time.asctime(),flush=True)
with (stage/'run.log').open('w') as stream:
 result=sp.run(['bash','-c',setup+'ulimit -c 0 && exec root -n -l -b -q "$1"','config',expr],cwd=stage,stdout=stream,stderr=sp.STDOUT)
log=(stage/'run.log').read_text(errors='replace')
print('end',result.returncode,time.asctime(),[l for l in log.splitlines() if l.startswith(('ACTUAL ','PHRandomSeed: using fixed seed','CHECKDONE'))],flush=True)
if result.returncode:
 print(log[-2300:]);sys.exit(1)
assert len((stage/'events.csv').read_text().splitlines())==int(count)+1
(stage/'complete.txt').write_text(str(time.time()))
