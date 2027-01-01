"""Run packed single-segment payloads. Skip every validated checkpoint."""
from pathlib import Path
import os,sys,subprocess as sp,json,hashlib,tempfile,fcntl,time,shutil
os.umask(0o077)
base=Path(__file__).resolve().parent
root=Path(os.environ['LFSTORE'])
key=sys.argv[1];stage=key[0]
if stage=='H':
 os.execv(sys.executable,[sys.executable,'-Bu',str(base/'select_hosts.py'),key[1:]])
assert stage in ('A','B')
p=root/'bundles'/key
job=json.loads(p.read_text())
if stage=='B':assert (root/'done'/job['parent']).exists()
def execute():
 for unit,t in job['parts']:
  u=root/'units'/unit
  mark=u/(stage+'_'+t+'.ok')
  if mark.exists():continue
  if stage=='B':assert (u/'A_prep.ok').exists()
  with (u/(stage+'_'+t+'.lock')).open('a') as lk:
   fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
   if mark.exists():continue
   with tempfile.TemporaryDirectory(dir=os.environ['_CONDOR_SCRATCH_DIR'])as tmp:
    env=dict(os.environ,_CONDOR_SCRATCH_DIR=tmp)
    print('START',unit,t,time.time(),flush=True)
    rc=sp.call([sys.executable,'-Bu',str(base/'worker.py'),stage,unit,t],env=env)
    if rc:sys.exit(rc)
    assert mark.exists()
    print('END',unit,t,time.time(),flush=True)
 (root/'done'/key).touch()
execute()
