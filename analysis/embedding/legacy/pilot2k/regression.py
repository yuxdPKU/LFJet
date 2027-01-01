"""Validate the private library by replaying the exact old Geant4 input."""
from study import *
old=P((w/'io20/current.txt').read_text().strip())
tag='B_s18731_L_PCp'
p=old/'reco/init_test'/tag
q=root/'iso_compare'
if sys.argv[1]=='check':
    for f in ['merge','hit_keys','tracks','tracked','acts','selected_pv']:
        print(f,(p/(f+'.csv')).read_bytes()==(q/(f+'.csv')).read_bytes())
    print([x for x in (q/'reco.log').read_text(errors='ignore').splitlines()if 'Number of candidates' in x])
else:
    q.mkdir()
    for f in ['slots.txt','hosts.json','JetSVCheck.h','JetMerge.h','sv.dat','Fun4All_LF_jet_seed.C','KFParticle_selections.C','hosts.dat']:
        shutil.copyfile(p/f,q/f)
    for f in ['masks.dat','sim.root',next(p.glob('DST_COMBINED*root')).name]:(q/f).symlink_to((p/f).resolve())
    code=(p/'repeat.sh').read_text().replace(str(p)+'/',str(q)+'/')
    code=code.replace('export LFSEG=',f"""export LD_LIBRARY_PATH="{root}/frozen/lib:$LD_LIBRARY_PATH"
export ROOT_INCLUDE_PATH="{root}/frozen/include:$ROOT_INCLUDE_PATH"
test -s "{root}/frozen/include/lfjet/LFJetGlobalVertexReco.h"
test -s "{root}/frozen/lib/libLFJetVertexSelection.so"
export LFSEG=""")
    (q/'regression.sh').write_text(code.replace('touch repeat.ok','touch regression.ok'))
    launch(root,'regression',[q.name])
