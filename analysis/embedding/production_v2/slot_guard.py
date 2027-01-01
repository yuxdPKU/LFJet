#!/usr/bin/env python3
"""Bounded Linux slot supervisor. Reap orphaned ROOT helpers before group checks."""
import ctypes,os,sys,time,signal,subprocess
if ctypes.CDLL(None).prctl(36,1,0,0,0)!=0:raise RuntimeError('Cannot install child subreaper')
def interrupted(*args):raise KeyboardInterrupt
for s in [signal.SIGINT,signal.SIGTERM,signal.SIGHUP]:
    signal.signal(s,interrupted)
assert sys.argv[1]=='--timeout' and sys.argv[3]=='--'
p=subprocess.Popen(sys.argv[4:],start_new_session=True)
def live():
    p.poll()
    if p.returncode is not None:
        try:
            while os.waitpid(-p.pid,os.WNOHANG)[0]:pass
        except ChildProcessError:pass
    try:os.killpg(p.pid,0);return True
    except ProcessLookupError:return False
try:status=p.wait(timeout=float(sys.argv[2]))
except subprocess.TimeoutExpired:status=124
except KeyboardInterrupt:status=130
finally:
    for s in [signal.SIGINT,signal.SIGTERM,signal.SIGHUP]:signal.signal(s,signal.SIG_IGN)
    for sig in [signal.SIGTERM,signal.SIGKILL]:
        if not live():break
        try:os.killpg(p.pid,sig)
        except ProcessLookupError:break
        for i in range(450):
            if not live():break
            time.sleep(.1)
    if live():raise RuntimeError('Cleanup verification failed for process group '+str(p.pid))
sys.exit(status if status>=0 else 128-status)
