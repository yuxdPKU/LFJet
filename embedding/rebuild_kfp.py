#!/usr/bin/env python3
"""Rebuild the KFP trees using published embedded track DSTs, then compare histograms."""
import os, sys, json, resource, shutil, tempfile, subprocess, time
from pathlib import Path
from run_reference import HERE, REF, PREFIX, UPSTREAM, git_bytes
from replay_reference import parent

def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    if git_bytes("rev-parse","HEAD").decode().strip()!=REF or git_bytes("status","--porcelain","--","TrkEmbedding"):
        raise ValueError("Reference source changed")
    work=Path(tempfile.mkdtemp(prefix="kfp_replay_",dir=HERE/'out'))
    print('Replay',work,flush=True)
    tags=['wK79516_s00000_c0','wL79516_s00000_c1','wA79516_s00000_c2']
    source=UPSTREAM/'TrkEmbedding'
    macro=git_bytes('show',REF+':TrkEmbedding/emb/v2l/code/effemb3t.C').decode()
    (work/'effemb3t.C').write_text(macro.replace(PREFIX,str(source)))
    for tag in tags:
        p=work/tag;p.mkdir()
        for name in ['Fun4All_HF_Polyseed.C','HF_selections_Oct26.C']:
            shutil.copyfile(source/'emb/code/kfp'/name,p/name)
        dst=parent/'v2lm_79516'/tag/('emb_'+tag+'.root')
        assert dst.stat().st_size>0
        link=p/('DST_TRKR_TRACKS_run3pp_emb_'+tag.replace('_','x')+'-00079516-00000.root')
        link.symlink_to(dst)
        cmd='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 2; exec root -l -q -b "$1"'
        now=time.monotonic()
        with (p/'kfp.log').open('w') as log:
            q=subprocess.run(['bash','--norc','-c',cmd,'ref',f'Fun4All_HF_Polyseed.C(-1,"{link.name}","{p}/kout/",0)'],cwd=p,stdout=log,stderr=subprocess.STDOUT)
        print('KFP',tag,'rc',q.returncode,'wall_s',round(time.monotonic()-now,1),flush=True)
        if q.returncode:raise RuntimeError((p/'kfp.log').read_text(errors='replace')[-500:])
        for k in ['pipi','ppi']:
            paths=[f for f in (p/'kout').rglob('*.root') if ('_'+k+'_reco_') in f.name]
            if len(paths)!=1:raise ValueError([tag,k,paths])
            (p/('kfp_'+k+'_'+tag+'.root')).symlink_to(paths[0])
    cmd='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 2; exec python3 -B -u -c "$1" "$2"'
    code="""import sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from replay_reference import evaluate
evaluate(Path.cwd(),['wK79516_s00000_c0','wL79516_s00000_c1','wA79516_s00000_c2'])
"""
    with (work/'eff.log').open('w') as log:
        r=subprocess.run(['bash','--norc','-c',cmd,'ref',code,str(HERE)],cwd=work,stdout=log,stderr=subprocess.STDOUT)
    print('Efficiency',r.returncode,flush=True)
    print(*(x[:160] for x in (work/'eff.log').read_text(errors='replace').splitlines() if x.startswith('CHECK')),sep=chr(10))
    if r.returncode:raise RuntimeError((work/'eff.log').read_text(errors='replace')[-500:])
if __name__=="__main__":main()
