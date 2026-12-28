#!/usr/bin/env python3
"""Retain the original first event solely for initialization on the discrepant segment."""
from study import *
from launch import launch
bulk=root/'reco'
special=bulk/'init_all'
def copy(p,q,files):
    for name in files:shutil.copyfile(p/name,q/name)
def prep(seg):
    s=f's{seg:05d}'
    pack=root/('snapshot_'+s)
    q=special/('init_'+s);q.mkdir(parents=True)
    assert min(int(h['raw_entry'])for h in json.loads((pack/'hosts.json').read_text()))>0
    copy(pack,q,['hosts.dat','slots.txt','hosts.json','Fun4All_LF_jet_seed.C'])
    src=(pack/'JetMerge.h').read_text()
    src=once(src,'if(target==targets.end())return Fun4AllReturnCodes::ABORTEVENT;', 'if(target==targets.end())return m_n==1?Fun4AllReturnCodes::EVENT_OK:Fun4AllReturnCodes::ABORTEVENT;')
    src=once(src,'    snapshot("before",dh);','    if(m_n==1)return Fun4AllReturnCodes::EVENT_OK;\n    snapshot("before",dh);')
    (q/'JetMerge.h').write_text(src)
    shutil.copyfile(pack/'KFParticle_selections.C',q/'KFParticle_selections.C')
    (q/'create.sh').write_text(once((pack/'snapshot.sh').read_text(),'touch snapshot.ok','touch create.ok'))
    return q.name
def compare(seg,mode,task):
    s=f's{seg:05d}'
    pack=special/('init_'+s)
    for name in ['hit_keys.csv','masks.dat','merge.csv']:
        assert (pack/name).read_bytes()==(root/('snapshot_'+s)/name).read_bytes()
    p=bulk/(mode+'_'+s+'_'+task)
    q=special/p.name;q.mkdir()
    copy(p,q,['hosts.dat','slots.txt','hosts.json','JetSVCheck.h','KFParticle_selections.C','sv.dat'])
    for name in (['masks.dat'] if task=='DATA' else ['sim.root','masks.dat']):(q/name).symlink_to((p/name).resolve())
    rawfile=next(p.glob('DST_COMBINED*root'))
    (q/rawfile.name).symlink_to(pack/('raw.root' if mode=='B'else 'hits.root'))
    n=len(read(pack/'merge.csv'))
    m=once((p/'JetMerge.h').read_text(),'if(target==targets.end())return bad;','if(target==targets.end())return m_n==1?Fun4AllReturnCodes::ABORTEVENT:bad;')
    (q/'JetMerge.h').write_text(m)
    shutil.copyfile(p/'Fun4All_LF_jet_seed.C',q/'Fun4All_LF_jet_seed.C')
    cmd=once((p/'full.sh').read_text(),f'jet_seed.C({n},',f'jet_seed.C({n+1},')
    cmd=once(cmd,str(p)+'/',str(q)+'/')
    (q/'repeat.sh').write_text(once(cmd,'touch ../full.ok' if 'touch ../full.ok' in cmd else 'touch full.ok','touch repeat.ok'))
    return q.name
if __name__=='__main__':
    os.umask(0o077)
    ids=[int(p.name[1:])for p in folders if p.name!='s15412']
    assert len(ids)==19
    if sys.argv[1]=='prepare':
        special.mkdir()
        (special/'init_s18731').symlink_to(bulk/'init_test/init_s18731')
        launch(special,'create',[prep(s)for s in ids if s!=18731])
    if sys.argv[1]=='repeat':
        names=json.loads((root/'tasks.json').read_text())+['DATA']
        jobs=[]
        for seg in ids:
            for mode in 'BC':
                for task in names:
                    if seg==18731 and task=='L_PCp':continue
                    jobs.append(compare(seg,mode,task))
        assert len(jobs)==378
        launch(special,'repeat',jobs)
