#!/usr/bin/env python3
"""Check 79516 pool headers in the raw and Seed streams before replay. No PV approval here."""
from pathlib import Path
import csv, json, math, collections, os, sys, time, tempfile
def verify(pool):
    os.umask(0o077)
    begin=time.time()
    dest=Path(tempfile.mkdtemp(prefix='keys_',dir=pool))
    print('Dest',dest,flush=True)
    cfg=json.loads((pool.parent/'jet_sync_79516_0nfmwuy_/sync.json').read_text())
    groups=collections.defaultdict(list)
    with (pool/'candidates.csv').open() as f:
        for v in csv.DictReader(f):
            groups[int(v['block_hint'])].append(v)
    mask=sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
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
            assert run==79516 and ev not in result
            result[ev]=(i//4,bco,gl)
        f.Close()
        return result

    keysout=dest/'inputs.csv'
    ok=bad=both=0
    blocks=sorted(groups)
    spread=sorted(set([blocks[0],blocks[-1],max(blocks,key=lambda k:len(groups[k]))]+blocks[::50]))
    blocks=spread+[g for g in blocks if g not in spread]
    previous={}
    if len(sys.argv)>2:
        with Path(sys.argv[2]).open() as f:
            for row in csv.DictReader(f):
                if row.get('verified')=='1':
                    previous[int(row['event'])]=row
    reused=0
    with keysout.open('w')as g:
        wr=csv.writer(g)
        wr.writerow(['segment','event','seed_entry','raw_entry','bco','scaled_gl1','verified'])
        for m,n in enumerate(blocks):
            if all(int(x['event']) in previous for x in groups[n]):
                for z in groups[n]:
                    r=previous[int(z['event'])]
                    assert int(r["segment"])==n and int(r['scaled_gl1'])&mask==int(z["trigger_mask"])
                    wr.writerow([r[k] for k in ('segment','event','seed_entry','raw_entry','bco','scaled_gl1','verified')])
                    ok+=1
                reused+=1
                continue
            def path(f):
                return Path(f.replace('-00000.root','-%05d.root'%n))
            try:
                a=keys(path(cfg['combined']))
                b=keys(path(cfg['input']['seed']))
                both+=int(a==b)
                for z in groups[n]:
                    ev=int(z['event'])
                    r=a.get(ev,(-1,0,0));s=b.get(ev,(-1,0,0))
                    valid=(r[0]>=0 and s[0]>=0 and r[1:]==s[1:] and (r[2]&mask)==int(z['trigger_mask']))
                    wr.writerow([n,ev,s[0],r[0],r[1],r[2],int(valid)])
                    ok+=int(valid);bad+=int(not valid)
            except Exception as exc:
                print('Error',n,str(exc)[:160])
                bad+=len(groups[n])
            if (m+1)%50==0 or m+1==len(spread):
                g.flush()
                print('progress',m+1,ok,bad,round(time.time()-begin,2),flush=True)
                if bad>12:raise RuntimeError('Check DST grouping before proceeding.')
    info=dict(hosts_ok=ok,hosts_bad=bad,blocks=len(blocks),reused_blocks=reused,new_blocks_same_full_headers=both,wall_s=round(time.time()-begin,2))
    print(info)
    (dest/'stats.json').write_text(json.dumps(info))
    assert ok==2000 and bad==0
if __name__=="__main__":verify(Path(sys.argv[1]))
