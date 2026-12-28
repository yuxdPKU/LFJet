#!/usr/bin/env python3
"""Reread the frozen merged-hit configuration. Clone outputs at a fresh path for each diagnostic."""
from pathlib import Path
import os,csv,shutil,json,sys,tempfile,hashlib
from launch import launch,base
here=Path(__file__).resolve().parent

def prepare(src):
    os.umask(0o077)
    tasks=json.loads((src/'tasks.json').read_text())
    assert len(tasks)==9 and len(set(tasks))==9
    hosts=list(csv.DictReader((src/'common/hosts_79516_00000.csv').open()))
    out=Path(tempfile.mkdtemp(prefix='acts_sv_',dir=base/'out'))
    print("New session",out,flush=True)
    (out/'common').symlink_to(src/'common',target_is_directory=True)
    (out/'original.txt').write_text(str(src))
    (out/'tasks.json').write_text(json.dumps(tasks))
    for key in tasks+['DATA']:
        old='first' if key in ['DATA','KS_JC'] else 'rest'
        orig=src/key/old
        job=out/key
        dst=job/'acts'
        dst.mkdir(parents=True)
        if key!='DATA':(job/'sim.root').symlink_to(src/key/'sim.root')
        for f in ['KFParticle_selections.C','JetMerge.h','hosts.dat']:shutil.copyfile(orig/f,dst/f)
        shutil.copyfile(here/'JetSVCheck.h',dst/'JetSVCheck.h')
        code=(orig/'Fun4All_LF_jet_seed.C').read_text()
        include='#include "JetMerge.h"'
        step='se->registerSubsystem(new JetTracks());'
        assert code.count(step)==code.count(include)==1
        code=code.replace(include,include+'\n#include "JetSVCheck.h"\nR__LOAD_LIBRARY(libtrack_reco.so)').replace(step,step+'\n        se->registerSubsystem(new JetSVCheck());')
        (dst/'Fun4All_LF_jet_seed.C').write_text(code)
        with (dst/'sv.dat').open('w') as f:
            for tag in (tasks if key=='DATA' else [key]):
                side=(src/tag/'truth.txt').read_text().splitlines()
                assert len(side)==len(hosts)==18
                for i,(record,h) in enumerate(zip(side,hosts)):
                    a=record.split()
                    assert int(a[0])==i and int(a[2])==1 and max(abs(float(h[co])-float(a[3+j]))for j,co in enumerate('xyz'))<1e-7
                    print(tag,i,h['event'],*a[9:12],file=f)
        script=(src/key/(old+'.sh')).read_text()
        script=script.replace('cd "'+old+'"','cd "acts"').replace('touch ../'+old+'.ok','test -s acts.csv\ntouch ../acts.ok')
        assert 'cd "acts"' in script and 'touch ../acts.ok' in script and 'new.13' in script
        (job/'acts.sh').write_text(script)
    return out,tasks+['DATA']

if __name__=="__main__":
    src=(base/'out'/'jet_cones_i8lzap6e').resolve()
    directory,tasks=prepare(src)
    if '--run' in sys.argv:launch(directory,'acts',tasks)
