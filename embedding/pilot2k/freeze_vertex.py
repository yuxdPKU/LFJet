"""Freeze the LFJet vertex code for the original HighestOccupancy pilot."""
from study import *
from subprocess import run as execute,check_output
prefix=root/'frozen'
inc=prefix/'include/lfjet'
lib=prefix/'lib'
inc.mkdir(exist_ok=True,parents=True)
lib.mkdir(exist_ok=True)
commit='0a7ce57'
lf=base.parent.parent
for key in ['LFJetGlobalVertexReco','LFJetVertexSelection']:
    for ext in ('cc','h'):
        f=key+'.'+ext
        (inc/f).write_bytes(check_output(['git','-C',str(lf),'show',commit+':src/'+f]))
for f in P('/sphenix/u/xyu3/install/include/lfjet').glob('*.h'):
    if not (inc/f.name).exists():shutil.copyfile(f,inc/f.name)
for name in ['libLFJetReco.so','libLFJetMCWriters.so']:
    shutil.copyfile('/sphenix/u/xyu3/install/lib/'+name,lib/name)
cmd="""source /opt/sphenix/core/bin/sphenix_setup.sh -n new.13 >/dev/null || exit 1
set -e
g++ -O2 -fPIC -shared $(root-config --cflags) -isystem "$OFFLINE_MAIN/include" -Iinclude include/lfjet/LFJetGlobalVertexReco.cc include/lfjet/LFJetVertexSelection.cc -L"$OFFLINE_MAIN/lib" -L"$OFFLINE_MAIN/lib64" -L"$ROOTSYS/lib" -lffaobjects -lglobalvertex -lglobalvertex_io -lphool -lSubsysReco -lCore -lRIO -lTree -Wl,-z,defs -o lib/libLFJetVertexSelection.so
ldd lib/libLFJetVertexSelection.so | grep 'not found' && exit 3
echo 'Vertex library ready'
"""
execute(['/bin/bash','--norc','-c',cmd],cwd=prefix,check=True)
(prefix/'source.txt').write_text(check_output(['git','-C',str(lf),'rev-parse',commit],text=True))
