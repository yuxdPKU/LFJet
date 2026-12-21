from pathlib import Path as P
import os, subprocess as sp, hashlib, shutil, sys, json, csv
project=P('/sphenix/user/xyu3/LFJet')
sys.path.insert(0,str(P(__file__).resolve().parents[1]))
from run28_inputs import BASE, PRODUCTION_MACRO, segment_record
macro=project/'macro'
side=P(__file__).resolve().parent
root=project/'analysis/out/MC/run28_controls/timing'
lib=P('/sphenix/u/xyu3/install')
setup='source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null && source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null && '
def run(branch,n,w):
  assert branch in ('nominal','finder','nonstream','sampa')
  _,stamp=segment_record(BASE/'Jet12GeV',0)
  for name,d in stamp['code_sha256'].items():
    test = (project/name) if name.startswith('macro/') else (lib/name)
    if name=='macro/Fun4All_LF_jet_sim.C':test=PRODUCTION_MACRO
    assert hashlib.sha256(test.read_bytes()).hexdigest()==d,test
  newroot=P(sp.check_output(['bash','-c',setup+'printf "%s" "$OFFLINE_MAIN"'],text=True).strip())
  assert newroot.name=='new.5',newroot
  trkr=(newroot/'rootmacros/Trkr_Reco.C').read_text()
  switch='crossingFinder->setTriggeredMode(!TRACKING::streaming_mode);'
  assert trkr.count(switch)==1
  if branch=='finder':trkr=trkr.replace(switch,'crossingFinder->setTriggeredMode(true);')
  adir=root/w/branch
  adir.mkdir(parents=True)
  (adir/'Trkr_Reco.C').write_text(trkr)
  shutil.copyfile(side/'TrackTimingProbe.h',adir/'TrackTimingProbe.h')
  shutil.copyfile(macro/'KFParticle_selections.C',adir/'KFParticle_selections.C')
  src=PRODUCTION_MACRO.read_text()
  src=src.split('  // Process calo calib')[0]
  src=src.replace('#include <Trkr_Reco.C>', '#include "Trkr_Reco.C"').replace('#include "KFParticle_selections.C"', '#include "KFParticle_selections.C"\n#include "TrackTimingProbe.h"')
  src=src.replace('  int data_or_mc = 1;', '  recoConsts::instance()->set_IntFlag("RANDOMSEED",314159);\n  int data_or_mc = 1;')
  if branch=='nonstream': src=src.replace('TRACKING::streaming_mode = true;', 'TRACKING::streaming_mode = false;')
  if branch=='sampa': src=src.replace('//G4TPC::sampa_tzero_bias = 0;', 'G4TPC::sampa_tzero_bias = 0;')
  assert 'save_mc_tracking_info();' in src and 'RANDOMSEED' in src
  src+='''
  std::cout << "CONFIG " << TRACKING::streaming_mode << " " << TRACKING::polyseed << " " << G4TPC::sampa_tzero_bias << " " << G4TPC::tpc_drift_velocity_reco << std::endl;
  se->registerSubsystem(new TrackTimingProbe());
  se->skip(nSkip);
  const int code=se->run(nEvents);
  const int total=se->EventCounter();
  se->End();
  se->PrintTimer();
  std::cout<<"TIMINGFIN "<<code<<" "<<total<<" "<<nEvents<<std::endl;
  gSystem->Exit(code||total!=nEvents?1:0);
}
#endif
'''
  (adir/'Fun4All_LF_jet_sim.C').write_text(src)
  args=[str(n)]
  for typ in ('g4','calo','truth','mbd'):
    label=typ+'.list'
    (adir/label).write_text(stamp['inputs'][typ]+'\n')
    args.append(json.dumps(label))
  args.append(json.dumps(str(adir)+'/'))
  args.append('0')
  cmd='Fun4All_LF_jet_sim.C('+','.join(args)+')'
  print('Running',adir,flush=True)
  with (adir/'run.log').open('w') as log:
    code=sp.run(['bash','-c',setup+'ulimit -c 0 && exec root -l -b -q "$1"','timing',cmd],cwd=adir,stdout=log,stderr=sp.STDOUT).returncode
  log=(adir/'run.log').read_text(errors='replace').splitlines()
  print('finished',code,[t for t in log if t.startswith(('CONFIG','TIMINGFIN','PHRandomSeed: using fixed seed'))][:4],flush=True)
  if code or not (adir/'timing.csv').exists():
    print('\n'.join(log[-45:]),flush=True);sys.exit(1)
  data=list(csv.DictReader((adir/'timing.csv').open()))
  print('rows',len(data), data[:2], flush=True)
  assert len(data)==n and len(set(r['event']for r in data))==n
  print('sums',{k:sum(float(r[k])for r in data) for k in data[0]},flush=True)
if __name__=='__main__':
  for branch in sys.argv[3:]:run(branch,int(sys.argv[2]),sys.argv[1])
