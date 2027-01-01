#!/usr/bin/env python3
"""Retain the original first event solely for initialization on the discrepant segment."""
from study import *
from launch import launch
bulk=root/'reco'
special=bulk/'init_test'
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
def compare(seg,mode):
    s=f's{seg:05d}'
    pack=special/('init_'+s)
    for name in ['hit_keys.csv','masks.dat','merge.csv']:
        assert (pack/name).read_bytes()==(root/('snapshot_'+s)/name).read_bytes()
    p=bulk/(mode+'_'+s+'_L_PCp')
    q=special/p.name;q.mkdir()
    copy(p,q,['hosts.dat','slots.txt','hosts.json','JetSVCheck.h','KFParticle_selections.C','sv.dat'])
    for name in ['sim.root','masks.dat']:(q/name).symlink_to((p/name).resolve())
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
    ids=[18731]
    if sys.argv[1]=='prepare':launch(special,'create',[prep(s)for s in ids])
    if sys.argv[1]=='repeat':launch(special,'repeat',[compare(s,mode)for s in ids for mode in 'BC'])
