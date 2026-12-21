#!/usr/bin/env python3
"""Retire just the Run 29 wave1 products after the full result is independently usable."""
import json,fcntl,os,stat,hashlib,sys,tempfile,time
from pathlib import Path
from contextlib import ExitStack
sys.dont_write_bytecode=True
import campaign as cm

SHORT='wave1_20000'
FULL='full_40000'
C=cm.C
BASE=cm.BASE
M=cm.P/'analysis/out/MC'
A=M/'run29'
REG=A/'match_registry'
NEW_REG=A/FULL/'eta07_z10/match_registry'
CORR=cm.P/'analysis/out/merged_all_20261208/run3pp/calofitting/corrected/R04'
SAMPLES=('MB','Jet10GeV','Jet12GeV','Jet20GeV')
START=C/'monitor/retiring_wave1.json'
END=C/'monitor/retired_wave1.json'
need=cm.need

def regular(f):
    st=f.lstat()
    need(stat.S_ISREG(st.st_mode) and st.st_size>0, f)
    return st

def read(f):
    regular(f)
    return json.loads(f.read_bytes())

def atomic(f,obj):
    with tempfile.NamedTemporaryFile(mode='w',dir=f.parent,delete=False)as stream:
        json.dump(obj,stream,sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(stream.name,f)

def targets():
    result=[]
    for s in SAMPLES:
        result.extend([(BASE,BASE/s/'merge'/SHORT),(BASE,BASE/s/'match'/(SHORT+'_eta07')),
                       (C,C/'index_cache'/s/SHORT)])
    result.extend([(A,A/SHORT),(CORR,CORR/('run29_'+SHORT+'_eta07')),
                    (M,M/'run29_leading/wave1'),(M,M/'run29_leading/eta07/wave1')])
    return result

def roster():
    # Freeze individual identities. A new path, changed file or symlink blocks cleanup.
    files={}
    for anchor,folder in targets():
        if not os.path.lexists(folder):continue
        need(folder.resolve()==anchor.resolve()/folder.relative_to(anchor) and not folder.is_symlink(),folder)
        stack=[folder]
        while stack:
            f=stack.pop()
            st=f.lstat()
            need(st.st_uid==os.getuid() and not stat.S_ISLNK(st.st_mode),f)
            if stat.S_ISDIR(st.st_mode):
                files[str(f)]=[st.st_dev,st.st_ino]
                stack.extend(f.iterdir())
            else:
                need(stat.S_ISREG(st.st_mode),f)
                files[str(f)]=[st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns]
    return files

def verify_full():
    full=A/FULL/'eta07_z10'
    regular(full/'analysis_complete_utc.txt')
    regular(full/'checks/data.done')
    meta=read(full/'tables/provenance.json')
    need((meta['input_events'],meta['combined_label'],meta['input_mode'])==(40000000,'nominal','match'),meta['input_events'])
    for rel in ('factors.csv','corrections.root','fit_closure.csv','inclusive_fit_closure.csv','efficiency_axes.csv'):
        regular(full/'tables'/rel)
    dest=CORR.parent.parent/'eta07_z10/corrected/R04'/('run29_'+FULL+'_eta07_z10')
    result=read(dest/'inputs.json')
    need(result['mc_snapshot']==FULL and result['mc_factors_sha256']==cm.sha(full/'tables/factors.csv'),dest)
    need('eta07_z10' in meta['selection'] and meta['segments']==40000 and result['reco_primary_vertex_z_max_cm']==result['truth_production_z_max_cm']==10,dest)
    for k in ('pt5_inf','pt10_inf'):regular(dest/'artwork'/('v0_final_'+k+'.png'))
    channels={'all_'+ch+'_29.root' for ch in cm.runner.CHANNELS}
    claims={}
    for s in SAMPLES:
        folder=BASE/s/'merge'/FULL
        v=read(folder/'verified.json')
        need(v['tag']==FULL and v['sample']==s and v['code']==cm.code and set(v['root'])==channels,folder)
        for f,info in v['root'].items():
            st=regular(folder/f)
            need([st.st_size,st.st_mtime_ns]==info,folder/f)
        index=folder/'segments.jsonl'
        need(v['sha256']==cm.sha(index) and (folder.parent/'segments.jsonl').samefile(index),index)
        rows=index.read_bytes().splitlines(keepends=True)
        need(len(rows)==10000 and (folder/'segment_list.txt').read_text().splitlines()==[f'{i:06d}'for i in range(10000)],s)
        if not START.exists():
            first=folder.parent/SHORT/'segments.jsonl'
            if first.exists():need(first.read_bytes()==b''.join(rows[:5000]),first)
        for j in (0,5000):
            current=read(NEW_REG/f'match_{s}_{j}.json')
            need(current['variant']=='eta07_z10' and current['snapshot']==FULL and current['production']==cm.code and
                 current['sample']==s and current['first']==j and current['chunk']==500 and
                 current['source']==hashlib.sha256(b''.join(rows[j:j+5000])).hexdigest(),s)
            claim=REG/f'match_{s}_{j}.json'
            if not claim.exists():continue
            obj=read(claim)
            need(obj['sample']==s and obj['first']==j and obj['chunk']==500 and obj['production']==cm.code and
                 obj['source']==hashlib.sha256(b''.join(rows[j:j+5000])).hexdigest() and
                 obj['snapshot'] in ((FULL,SHORT) if j==0 else (FULL,)),claim)
            if obj['snapshot']!=FULL:
                claims[claim]=dict(obj,snapshot=FULL)
        for j in range(0,10000,500):
            stem=f'matched_{j:06d}_{j+499:06d}.root'
            ref=BASE/s/'match'/(FULL+'_eta07_z10')/stem
            regular(ref)
            regular(full/'checks'/f'match_{s}_{j}.done')
            peer=ref.parent.parent/(SHORT+'_eta07')/stem
            if j<5000 and os.path.lexists(peer):
                legacy=ref.parent.parent/(FULL+'_eta07')/stem
                need(not peer.is_symlink() and not legacy.is_symlink() and legacy.samefile(peer),peer)
    return claims

def idle():
    for site in cm.PLAN:
        args=['condor_q','-name',site+'.sdcc.bnl.gov','xyu3','-constraint',
              'Owner=="xyu3" && (LFJetCampaign=="LFJet-run29-offline" || LFJetCampaign=="LFJet-run29-offline-z10" || LFJetCampaign=="LFJet-run29-z10-check" || LFJetCampaign=="LFJet-merge-run29" || LFJetCampaign=="LFJet-index-run29" || LFJetCampaign=="LFJet-pp-run29")','-af','ClusterId','ProcId']
        if cm.cmd(args,50).strip():return False
    return True

def retire(apply):
    if END.is_file():
        print('Already retired',read(END));return
    if not (A/FULL/'eta07_z10/checks/data.done').is_file():
        print('Waiting for full_40000 matching, analysis and corrected data. No deletion.');return
    with ExitStack()as stack:
        for lock in [C/'monitor'/(s+'.lock')for s in sorted(SAMPLES)]+[REG/'.submit.lock', NEW_REG/'.submit.lock']:
            f=stack.enter_context(lock.open('a'))
            try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:
                print('Waiting for writer lock',lock);return
        if END.exists():return
        if not idle():
            print('Waiting for active jobs');return
        updates=verify_full()
        remaining=roster()
        if not apply:
            print('Eligible',len(remaining),'entries, claims',len(updates));return
        if not START.exists():
            atomic(START,{'entries':remaining,'time':time.time()})
        plan=read(START)['entries']
        need(all(plan.get(p)==v for p,v in remaining.items()),'wave1 contents changed')
        for claim,obj in updates.items():atomic(claim,obj)
        need(not verify_full(),'claims still point to wave1')
        for k in sorted(remaining,key=lambda p:len(Path(p).parts),reverse=True):
            path=Path(k)
            st=path.lstat()
            if len(plan[k])==2:
                need(stat.S_ISDIR(st.st_mode) and [st.st_dev,st.st_ino]==plan[k],path)
                path.rmdir()
            else:
                need(stat.S_ISREG(st.st_mode) and [st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns]==plan[k],path)
                path.unlink()
        need(not roster() and not verify_full(),'final verification failed')
        atomic(END,dict(snapshot=FULL,variant='eta07_z10',finished=time.time(),entries=len(plan),full_matches=80))
        START.unlink()
        print('Retired wave1 products',read(END))

if __name__=='__main__':
    need(sys.argv[1:] in (['--check'],['--apply']),'specify --check or --apply')
    retire(sys.argv[1]=='--apply')


