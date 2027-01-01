#!/usr/bin/env python3
"""Apply the frozen pilot QA with the initialized skim paths. Run under new.13."""
import os
os.environ['IO20_BULK']='yes'
from study import *
assert root.name=='reco'
assert (root/'init_all/repeat/state').read_text().strip()==''
def location(m,s,task):
    key=m+'_'+s+'_'+task
    if m=='A' or s=='s15412':return root/key
    sub='init_test' if s=='s18731' and task=='L_PCp' else 'init_all'
    p=root/sub/key
    assert (p/'repeat.ok').is_file(),p
    return p
def snap(s):
    if s=='s15412':return root/('snapshot_'+s)
    return root/'init_all'/('init_'+s)
orig=(base/'compare.py').read_text()
orig=once(orig,"p=root/(mode+'_'+s.name+'_'+tag)","p=location(mode,s.name,tag)")
assert orig.count("root/('B_'+s.name+'_'+tag)")==2
orig=orig.replace("root/('B_'+s.name+'_'+tag)","location('B',s.name,tag)")
orig=once(orig,"tm(root/('snapshot_'+s.name))","tm(snap(s.name))")
orig=once(orig,"prefix='qa_'","prefix='qa_init_'")
orig=once(orig,"*[round(x,7) for x in q.values()]","*q.values()")
sys.argv=['compare.py','ABC']
exec(compile(orig,'compare.py','exec'))
def tally(vs,keys):return {k:round(sum(v[k]for v in vs),6)for k in keys}
roll={'prep':tally(prep,['cpu','wall']),'routes':{},'updated_segments':19}
for m in modes:
    sub=[x for x in rows if x['mode']==m]
    assert len(sub)==200
    check=['merge','hit_keys','tracks','tracked','acts','selected_pv','kfp_equal','match_equal']
    stats=tally(sub,check+['kfp_rows','track_count','n_acts_fail','wall','cpu','bytes_read'])
    stats['peak_mib']=max(x['rss_kb']for x in sub)/1024
    stats['including_prep_job_h']=(stats['wall']+(0 if m=='A'else roll['prep']['wall']))/3600
    stats['diffs']=[{k:x[k] for k in ['segment','task']+check}for x in sub if not all(x[k]for k in check)]
    for ctrl in (0,1):
        items=[x for x in outrec if x['mode']==m and x['control']==ctrl]
        assert len(items)==468
        stats['control' if ctrl else 'probes']=tally(items,['pair','silicon','kfp','final','linked'])
    roll['routes'][m]=stats
roll['identical_BC']=sum(x['same_as_B'] for x in rows)
assert len(folders)==20
roll['sizes']={f:sum((snap(s.name)/f).stat().st_size for s in folders)for f in ('raw.root','hits.root','masks.dat')}
(out/'warmup.json').write_text(json.dumps(roll,indent=2))
print('Preparation',roll['prep'],'total sizes',roll['sizes'],'B=C',roll['identical_BC'])
