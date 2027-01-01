#!/usr/bin/env python3
"""Bounded slot worker, invoked only via the LFJet process group guard."""
import os,sys,json,time,shutil,re,subprocess,tarfile,hashlib,csv,tempfile,traceback
from pathlib import Path as P
os.umask(0o077)
base=P(__file__).resolve().parent
prod=P(os.environ['LFSTORE'])
step,unit,which=sys.argv[1:]

label=step+'_'+which
assert step in ['A','B'] and re.fullmatch('u[0-9]+',unit)
u=prod/'units'/unit
r=P(tempfile.mkdtemp(prefix='lfjet_',dir=os.environ['_CONDOR_SCRATCH_DIR']))
os.environ['T20_SCRATCH']=str(r)
shutil.copyfile(u/'settings.json',r/'settings.json')
import study as S
from sample import prepare
from check_truth import check
cfg=S.cfg
assert cfg['unit']==unit and (which in cfg['tasks']+['DATA'] if step=='B' else which=='prep')
seg=cfg['segment']
tag=f's{seg:05d}'
sub=r/tag
batch=r/'b00'
plan=u/'events.csv'
start=time.monotonic()
timing={}
def read_headers():
    import ROOT as R
    R.gROOT.SetBatch(True)
    R.gSystem.Load("libffarawobjects")
    R.gSystem.Load("libg4dst")
    assert R.gInterpreter.Declare("""
    #include <ffaobjects/EventHeader.h>
    #include <ffarawobjects/Gl1Packet.h>
    #include <vector>
    std::vector<unsigned long long> readJetKeys(TTree* t) {
      TObject *header=nullptr,*gl1=nullptr;
      t->SetBranchStatus("*",0);
      t->SetBranchStatus("DST#EventHeader*",1);
      t->SetBranchStatus("DST#GL1#GL1RAWHIT*",1);
      t->SetBranchAddress("DST#EventHeader",&header);
      t->SetBranchAddress("DST#GL1#GL1RAWHIT",&gl1);
      std::vector<unsigned long long> out;
      for(long long j=0;j<t->GetEntries();++j) {
        if(t->GetEntry(j)<=0)throw std::runtime_error("Missing entry");
        auto *e=dynamic_cast<EventHeader*>(header);
        auto *g=dynamic_cast<Gl1Packet*>(gl1);
        if(!e||!g)throw std::runtime_error("Missing EventHeader or GL1");
        out.push_back(e->get_RunNumber());out.push_back(e->get_EvtSequence());
        out.push_back(g->getBCO());out.push_back(g->lValue(0,"ScaledVector"));
      }
      t->ResetBranchAddresses();return out;
    }""")
    def keys(p):
        f=R.TFile.Open(str(p))
        assert f and not f.IsZombie() and not f.TestBit(R.TFile.kRecovered)
        t=f.Get("T")
        entries=list(map(int,R.readJetKeys(t)))
        assert len(entries)==4*t.GetEntries()
        result={}
        for i in range(0,len(entries),4):
            run,ev,bco,gl=entries[i:i+4]
            assert run==cfg["run"] and ev not in result
            result[ev]=(i//4,bco,gl)
        f.Close()
        return result,len(entries)//4
    return keys(cfg['raw'])
def save(target,src):
    tmp=target.with_suffix(target.suffix+'.working')
    shutil.copyfile(src,tmp)
    tmp.replace(target)
def run(folder,script,finish):
    if (folder/finish).exists():return
    b=time.monotonic()
    print('begin',folder.name,flush=True)
    rc=subprocess.call(['/bin/bash','--norc',script],cwd=folder)
    timing[folder.name]=round(time.monotonic()-b,3)
    print('task',folder.name,script,rc,timing[folder.name],flush=True)
    if rc or not (folder/finish).exists():
        for name in ['sim.log','reco.log']:
            if (folder/name).is_file():save(u/(label+'_'+folder.name+'_'+name),folder/name)
        raise RuntimeError((folder.name,script,rc))
def archive(target,paths):
    tmp=u/(target+'.partial')
    with tarfile.open(tmp,'w')as ta:
        for f in paths:
            if f.is_file() and not f.is_symlink():ta.add(f,str(f.relative_to(r)),recursive=False)
    tmp.replace(u/target)
def restore(name):
    with tarfile.open(u/name,'r')as ta:
        for item in ta:
            assert item.isfile() and not P(item.name).is_absolute() and '..' not in P(item.name).parts
            dest=r/item.name;dest.parent.mkdir(parents=True,exist_ok=True)
            with dest.open('wb')as o:shutil.copyfileobj(ta.extractfile(item),o)
def preload():
    for path,expected in cfg['hash'].items():
        assert hashlib.sha256(P(path).read_bytes()).hexdigest()==expected,path
    rows=S.read(plan)
    from staging import stage
    for key in ('raw','calo'):
        if cfg[key+'_ost']==700 or os.environ.get('LF_RETRY')=='1':
            cached=stage(P(cfg[key]),prod/'cache')
            if key=='raw':cfg['raw']=str(cached)
            else:cfg['calo_cache']=str(cached)
    raw,n=read_headers()
    sub.mkdir()
    for h in rows:
        assert int(h['run'])==S.run and int(h['segment'])==seg and h['unit']==unit
        idx,bco,gl=raw[int(h['event'])]
        assert (gl&sum(1<<i for i in (12,15,20,21,22,23,32,33,34)))==int(h['trigger_mask'])!=0
        assert abs(float(h['z'])-float(h['jet_z']))<1e-4 and float(h['jet_pt'])>5 and int(h['bc'])==0
        h.update(raw_entry=str(idx),bco=str(bco),scaled_gl1=str(gl),gt10=int(float(h['jet_pt'])>10),batch=0)
    rows.sort(key=lambda v:int(v['raw_entry']))
    for i,h in enumerate(rows):h['slot']=i
    (sub/'hosts.json').write_text(json.dumps(rows))
    (sub/'entries.txt').write_text(str(max(int(h['raw_entry']) for h in rows)+1))
    lut={h['event']:i for i,h in enumerate(rows)}
    assert 0<len(rows)==len(lut)<=32
    q=r/('prep_'+tag+'_DATA')
    if (u/'cache_pack.tar').exists():
        restore('cache_pack.tar')
        assert (q/'pack.ok').exists()
    else:
        q=r/S.job(sub,'prep','DATA','pack',lut)
        run(q,'pack.sh','pack.ok')
        archive('cache_pack.tar',[q/f for f in ('pack.ok','merge.csv','masks.dat','raw.root','hit_keys.csv','reco.log')])
    _,names=prepare(batch,rows,0)
    for name in names:
        old='cache_sim_'+name+'.tar'
        if (u/old).exists():
            restore(old)
            assert (batch/name/'simulate.ok').exists()
        else:
            run(batch/name,'simulate.sh','simulate.ok')
            archive(old,list((batch/name).rglob('*')))
    check(batch)
    paths=[sub/'hosts.json',sub/'entries.txt']+[q/f for f in ('merge.csv','masks.dat','raw.root','hit_keys.csv','reco.log')]
    paths+=list(batch.rglob('*'))
    archive('A.tar',paths)
    save(u/'truth.json',batch/'plan.json')
def fit():
    restore('A.tar')
    check(batch)
    rows=json.loads((sub/'hosts.json').read_text())
    lut={h['event']:i for i,h in enumerate(rows)}
    names=json.loads((batch/'tasks.json').read_text())
    paths=[]
    for name in [which]:
        old='cache_reco_'+name+'.tar'
        q=r/('B_'+tag+'_'+name)
        if (u/old).exists():
            restore(old)
            assert (q/'full.ok').exists()
            if name!='DATA':(q/'sim.root').symlink_to(batch/name/'sim.root')
        else:
            q=r/S.job(sub,'B',name,'full',lut)
            run(q,'full.sh','full.ok')
            archive(old,list(q.rglob('*')))
        paths.extend(q.rglob('*'))
    import audit
    audit.audit(batch,which)
    save(u/(label+'_responses.csv'),batch/'responses.csv')
    save(u/(label+'_checks.json'),batch/'checks.json')
    assert (u/('cache_reco_'+which+'.tar')).stat().st_size>0
if not (u/(label+'.ok')).exists():
    if step=='A':preload()
    else:
        assert (u/'A_prep.ok').is_file()
        fit()
    timing['total']=time.monotonic()-start
    (u/(label+'.json')).write_text(json.dumps(timing))
    if step=='B':
        result=S.read(u/(label+'_responses.csv'))
        assert len(result)==len(S.read(plan))*(len(cfg['tasks']) if which=='DATA' else 1)
        assert all(int(a['K'])<=int(a['S'])<=int(a['M'])<=int(a['T'])==1 for a in result)
    else:
        assert (u/'A.tar').is_file() and (u/'truth.json').is_file()
    (u/(label+'.ok')).touch()
