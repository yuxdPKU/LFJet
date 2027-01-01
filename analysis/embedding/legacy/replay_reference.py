#!/usr/bin/env python3
"""Compare the pinned efficiency macro to Zhenyu's masked Kshort and Lambda outputs."""
from pathlib import Path
import subprocess, sys, tempfile, os, json, re, resource
from run_reference import HERE, REF, UPSTREAM, git_bytes, PREFIX

parent = Path("/sphenix/tg/tg01/hf/yezhenyu/Hadronization/SIM/pp/analysis/LightFlavorRatios/hermes_tmp/emb/out")
def evaluate(path, tags):
    signed = {"K":"K_S0","L":"Lambda0","A":"Lambda0bar"}
    from array import array
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gSystem.Load("libg4dst")
    ROOT.gInterpreter.ProcessLine('.L '+str(path/'effemb3t.C'))
    comparisons=[]
    for tag in tags:
        original=parent/'v2l_79516'/tag
        masked=parent/'v2lm_79516'/tag
        name=signed[tag[1]]
        def item(folder,prefix,suffix='root'):
            return folder/(prefix+'_'+tag+'.'+suffix)
        for lane in ['0','x']:
            files=[item(masked,'kfp_pipi'),item(masked,'kfp_ppi'),item(original,'side'+lane,'txt'),item(masked,'pairs'),item(original,'vtx'+lane,'txt')]
            if (path/tag).is_dir():
                files[:2]=[item(path/tag,'kfp_pipi'),item(path/tag,'kfp_ppi')]
            saved=item(masked,'eff3t'+lane)
            if not all(f.is_file() for f in files+[saved]):
                raise ValueError('Missing shared input for '+tag+' '+lane)
            target=path/(tag+'_'+lane+'.root')
            print('REPLAY',tag,lane,flush=True)
            ROOT.effemb3t(*[str(f) for f in files+[target]])
            old=ROOT.TFile.Open(str(saved))
            new=ROOT.TFile.Open(str(target))
            keys=lambda f:{k.GetName() for k in f.GetListOfKeys() if k.GetClassName().startswith(('TH1','TH2'))}
            olds,news=keys(old),keys(new)
            assert olds and news
            mismatch=[]
            stats=[]
            for key in sorted(olds&news):
                x=old.Get(key); y=new.Get(key)
                if x.GetNcells()!=y.GetNcells() or x.GetDimension()!=y.GetDimension():
                    mismatch.append([key,'shape']); continue
                different=any(x.GetBinContent(b)!=y.GetBinContent(b) or x.GetBinError(b)!=y.GetBinError(b) for b in range(x.GetNcells()))
                axes=lambda h:[(a.GetNbins(),[a.GetBinLowEdge(i) for i in range(1,a.GetNbins()+2)]) for a in ([h.GetXaxis()] if h.GetDimension()==1 else [h.GetXaxis(),h.GetYaxis()])]
                if different or axes(x)!=axes(y) or x.GetEntries()!=y.GetEntries():mismatch.append([key,x.GetEntries(),y.GetEntries()])
                if name+'_vs' in key and key.startswith(('den_','num_','numw_')) and x.GetDimension()==1:
                    stats.append([key,x.GetEntries(),y.GetEntries()])
            if not stats:raise ValueError("No matching histograms")
            rec=dict(tag=tag,lane=lane,inputs=list(map(str,files)),reference=str(saved),common=len(olds&news),old_only=sorted(olds-news),new_only=sorted(news-olds),mismatch=mismatch,counts=stats)
            print('CHECK',tag,lane,rec['common'],len(mismatch),stats[0],flush=True)
            comparisons.append(rec)
            (path/'comparison.json').write_text(json.dumps(comparisons,indent=2))
            old.Close();new.Close()
def main():
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    if len(sys.argv)>1:
        evaluate(Path(sys.argv[1]),sys.argv[2:])
        return
    assert git_bytes("rev-parse","HEAD").decode().strip()==REF
    out=HERE/'out'
    out.mkdir(exist_ok=True)
    path=Path(tempfile.mkdtemp(dir=out,prefix="reference_replay_"))
    print('Replay',path,flush=True)
    # Resolve the include against this checkout, leaving the source file untouched.
    macro=git_bytes('show',REF+':TrkEmbedding/emb/v2l/code/effemb3t.C').decode()
    assert macro.count(PREFIX)==1
    (path/'effemb3t.C').write_text(macro.replace(PREFIX,str(UPSTREAM/'TrkEmbedding')))
    if git_bytes('status','--porcelain','--','TrkEmbedding/config','TrkEmbedding/util'):
        raise RuntimeError('Review local edits to the upstream cuts or binning')
    tags=['wK79516_s00000_c0','wL79516_s00000_c1','wA79516_s00000_c2']
    command='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 1; exec python3 -B -u "$@"'
    with (path/'replay.log').open('w') as f:
        q=subprocess.run(['bash','--norc','-c',command,'replay',str(Path(__file__).resolve()),str(path),*tags],cwd=path,stdout=f,stderr=subprocess.STDOUT)
    log=(path/'replay.log').read_text(errors='replace')
    for line in log.splitlines():
        if line.startswith(('CHECK','REPLAY')) or ('EFFEMB ' in line and 'generated' in line and not '    0 | candidates' in line):print(line[:195])
    if q.returncode:print(log[-1400:]);sys.exit(q.returncode)
    rows=json.loads((path/'comparison.json').read_text())
    assert len(rows)==2*len(tags)
    print('Mismatched histograms',sum(len(r['mismatch']) for r in rows))
if __name__=='__main__':
    main()
