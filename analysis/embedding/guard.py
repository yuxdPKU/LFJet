import os,sys,time,signal,subprocess
def stop(*args):raise KeyboardInterrupt
for sig in [signal.SIGTERM,signal.SIGHUP,signal.SIGINT]:signal.signal(sig,stop)
p=subprocess.Popen(sys.argv[2:],start_new_session=True)
def live():
 p.poll()
 try:os.killpg(p.pid,0);return True
 except ProcessLookupError:return False
try:code=p.wait(timeout=float(sys.argv[1]))
except subprocess.TimeoutExpired:code=124
except KeyboardInterrupt:code=130
finally:
 for sig in [signal.SIGTERM,signal.SIGHUP,signal.SIGINT]:signal.signal(sig,signal.SIG_IGN)
 for sig in [signal.SIGTERM,signal.SIGKILL]:
  if not live():break
  os.killpg(p.pid,sig)
  for i in range(100):
   if not live():break
   time.sleep(.05)
 if live():raise RuntimeError("cleanup failed pgid "+str(p.pid))
sys.exit(code)
