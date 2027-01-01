#!/usr/bin/env python3
"""Resume the pinned reference at KFParticle after a confirmed successful track fit."""
from pathlib import Path
import os, sys, json, shutil, resource, tempfile, time, subprocess
from run_reference import REF,HERE

def main(session):
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    d=session.resolve()
    if d.parent!=(HERE/'out').resolve(): raise ValueError('Not a reference session')
    meta=json.loads((d/'run.json').read_text())
    assert meta['commit']==REF
    prod,=list((d/'products').glob('w*'));tag=prod.name
    def item(p,ext='root'):return prod/(p+'_'+tag+'.'+ext)
    log=item('log','txt').read_text()
    assert 'poly rc 0' in log and 'jobc rc 0' in log and 'Finished' in (d/'work/p2/log_jobc.txt').read_text()
    assert item('emb').stat().st_size>0 and not (d/'resume.json').exists()
    work=Path(tempfile.mkdtemp(prefix='post_',dir=d/'work'))
    src=d/'TrkEmbedding/emb'
    for x in ('Fun4All_HF_Polyseed.C','HF_selections_Oct26.C'):
        shutil.copyfile(src/'code/kfp'/x,work/x)
    shutil.copyfile(src/'v2l/code/effemb3t.C',work/'effemb3t.C')
    stem=f"DST_TRKR_TRACKS_run3pp_emb_{tag.replace('_','x')}-00079516-{meta['settings']['segment']:05d}.root"
    (work/stem).symlink_to(item('emb'))
    print('Resume directory',work,flush=True)
    output=work/'kout'
    script=r'''source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 2
root -l -q -b "$1" > kfp.txt 2>&1
rc=$?
echo "KFP rc $rc"; if [ "$rc" != 0 ];then tail -20 kfp.txt;exit "$rc";fi
'''
    def run(cmd,*args):
        env={k:v for k,v in os.environ.items() if not k.startswith(('EMB','EFF','SIM','LIO_'))}
        env['HOME']='/sphenix/u/'+os.environ['USER']
        r=subprocess.run(['bash','--norc','-c',cmd,'reference',*args],cwd=work,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(r.stdout[-1200:],flush=True)
        if r.returncode:raise RuntimeError(r.returncode)
    start=time.monotonic()
    run(script,f'Fun4All_HF_Polyseed.C(-1,"{stem}","{output}/",0)')
    ktime=time.monotonic()-start
    for c in ['pipi','ppi']:
        files=[p for p in output.rglob('*.root') if c+'_reco' in p.name and ('pipi' not in p.name or c=='pipi')]
        if len(files)>1:raise RuntimeError(files)
        if files:shutil.copyfile(files[0],work/('kfp_'+c+'.root'))
        print('KFP files',c,files)
    for lane in ['0','x']:
        args=[work/'kfp_pipi.root',work/'kfp_ppi.root',item('side'+lane,'txt'),item('pairs'),item('vtx'+lane,'txt'),work/('eff'+lane+'.root')]
        expr='effemb3t.C('+','.join('"'+str(v)+'"' for v in args)+')'
        run('source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 2; root -l -b -q "$1" > "$2" 2>&1; rc=$?; grep "EFFEMB" "$2"; exit "$rc"',expr,'eff_'+lane+'.log')
        assert args[-1].stat().st_size>0
    for key in ('kfp_pipi','kfp_ppi','eff0','effx'):
        f=work/(key+'.root')
        if f.is_file():
            with f.open('rb') as r,item(key).open('xb') as out:shutil.copyfileobj(r,out)
    summary={'work':str(work),'resumed_at':'KFParticle','rc':0,'kfp_s':ktime,'post_total_s':time.monotonic()-start}
    (d/'resume.json').write_text(json.dumps(summary,indent=2))
    print(summary)
if __name__=='__main__': main(Path(sys.argv[1]))
