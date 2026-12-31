"""Check each source placement. Stage slow files once and resume partial copies."""
from pathlib import Path
import subprocess,fcntl,json,os
def stripes(files):
 out={}
 for i in range(0,len(files),40):
  a=files[i:i+40]
  for p in a:assert p.is_file()and p.stat().st_size>0,p
  v=subprocess.check_output(['lfs','getstripe','-i',*map(str,a)],timeout=120,text=True).split()
  assert len(v)==len(a),(len(v),len(a))
  out.update(zip(a,map(int,v)))
 return out
def stage(src,cache):
 dest=cache/src.name
 part=dest.with_suffix('.part')
 marker=dest.with_suffix('.json')
 with dest.with_suffix('.lock').open('a')as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  def signature():
   st=src.stat()
   return [str(src),st.st_ino,st.st_size,st.st_mtime_ns]
  sig=signature()
  if not marker.exists():
   assert not part.exists() and not dest.exists()
   tmp=marker.with_suffix('.tmp');tmp.write_text(json.dumps(sig));tmp.replace(marker)
  assert json.loads(marker.read_text())==sig
  if not dest.exists():
   with src.open('rb',buffering=0)as a,part.open('ab',buffering=0)as b:
    a.seek(b.tell())
    while True:
     chunk=a.read(4194304)
     if not chunk:break
     assert b.write(chunk)==len(chunk)
    os.fsync(b.fileno())
   assert signature()==sig and part.stat().st_size==sig[2]
   part.replace(dest)
  assert dest.stat().st_size==sig[2]
 return dest
