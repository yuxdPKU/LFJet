"""Track20 engineering pilot. One decay per copy. No high-jet quota."""
from pathlib import Path as P
import os,csv,random,json,hashlib,shutil,sys,math,tempfile,collections
os.umask(0o077)
base=P(__file__).resolve().parent
w=base.parent
a=w.parents[2]/'log/lftrk591_20x_20261224'
bulk=P('/sphenix/u/xyu3/hftg01/LFJet')
data=bulk/'run3pp/merge/run3pp_ana591_track20_20261224'
root=P(tempfile.mkdtemp(prefix='track20_smoke_',dir=bulk/'embedding'))
print(root,flush=True)
(base/'run_path.txt').write_text(str(root))
old=P((w/'pilot2k/run_path.txt').read_text().strip())
shutil.copytree(old/'common',root/'common')
cfg=json.loads((root/'common/sync.json').read_text())
cfg['combined']=cfg['combined'].replace('79516','79529')
cfg['input']['seed']=cfg['input']['seed'].replace('79516','79529')
(root/'common/sync.json').write_text(json.dumps({k:cfg[k] for k in ['combined','input']}))
for f in ['macro/KFParticle_selections.C','macro/Fun4All_LF_jet.C']:
 assert hashlib.sha256((a/f).read_bytes()).hexdigest()==json.loads((a/'freeze.json').read_text())['files'][f]
 shutil.copyfile(a/f,root/P(f).name)
for sub in ['lib','include/lfjet']:
 out=root/'frozen'/sub;out.mkdir(parents=True)
 for p in (P('/sphenix/u/xyu3/install')/sub).glob('libLFJet*.so' if sub=='lib' else '*.h'):shutil.copyfile(p,out/p.name)
def inputs():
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
            assert run==79529 and ev not in result
            result[ev]=(i//4,bco,gl)
        f.Close()
        return result


    f=R.TFile.Open(str(w/'out/track20_count_WK9Uu6/hosts_79529.root'));t=f.Get('hosts')
    assert t.GetEntries()==1079076
    t.SetEstimate(t.GetEntries()+1);n=t.Draw('event_id','','goff')
    ids=t.GetV1();pool=collections.defaultdict(list)
    for i in range(n):pool[int(ids[i])//1000].append(i)
    rng=random.Random(795290019)
    # A random sample of segments, no cut on jet momentum above the analysis threshold.
    seg=rng.sample(sorted(pool),6)
    print('draw',[(k,len(pool[k])) for k in seg],flush=True)
    found={};mask=sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
    for s in seg:
        path=lambda x:P(x.replace('-00000.root',f'-{s:05d}.root'))
        raw=keys(path(cfg['combined']))
        for i in pool[s]:
            assert t.GetEntry(i)>0
            e=int(t.event_id);idx,bco,trig=raw[e]
            assert trig&mask==int(t.trigger_mask) and t.jet_pt>5 and abs(t.jet_eta)<=.7 and abs(t.reco_zvtx)<10
            found[e]=dict(run='79529',event=str(e),segment=str(s),raw_entry=str(idx),bco=str(bco),scaled_gl1=str(trig),jet_pt=float(t.jet_pt),eta=float(t.jet_eta),phi=float(t.jet_phi),pc_plus=float(t.pc_plus_phi),pc_minus=float(t.pc_minus_phi),jet_z=float(t.reco_zvtx),gt10=int(t.jet_pt>10))
    f.Close()
    f=R.TFile.Open(str(data/'all_vertex_qa_79529.root'));t=f.Get('VertexQA')
    t.SetBranchStatus('*',0)
    for k in ['event','passed','run','mode','selected_svtx_key','svtx_key','svtx_x','svtx_y','svtx_z','svtx_crossing','svtx_ntracks']:t.SetBranchStatus(k,1)
    print('vertex entries',t.GetEntries(),flush=True)
    t.SetEstimate(50000)
    n=t.Draw('Entry$:event','||'.join(f'(event>={s*1000}&&event<{(s+1)*1000})' for s in seg),'goff')
    print('QA hits',n,flush=True)
    assert 0<n<50000
    indices=[(int(t.GetV1()[i]),int(t.GetV2()[i]))for i in range(n)if int(t.GetV2()[i]) in found]
    for idx,e in indices:
        t.GetEntry(idx);r=found[e];assert t.passed and t.run==79529 and t.event==e and 'x' not in r
        j=list(t.svtx_key).index(t.selected_svtx_key)
        r.update(x=float(t.svtx_x[j]),y=float(t.svtx_y[j]),z=float(t.svtx_z[j]),bc=int(t.svtx_crossing[j]),ntracks=int(t.svtx_ntracks[j]))
        assert r['bc']==0 and abs(r['z']-r['jet_z'])<1.e-4
    f.Close()
    assert len(indices)==len(found)
    labels=[i%8 for i in range(len(found))];rng.shuffle(labels)
    for h,k in zip(found.values(),labels):h.update(truth_bin=k)
    rows=[]
    for i,s in enumerate(seg):
        p=root/f's{s:05d}';p.mkdir()
        hosts=sorted([r for r in found.values() if int(r['segment'])==s],key=lambda h:int(h['raw_entry']))
        for slot,h in enumerate(hosts):h.update(batch=i,slot=slot)
        for name in ('hosts','targets'):(p/(name+'.json')).write_text(json.dumps(hosts))
        (p/'vertex.ok').touch()
        rows+=hosts
    with (root/'manifest.csv').open('w')as g:
        wr=csv.DictWriter(g,rows[0]);wr.writeheader();wr.writerows(rows)
    print('validated',len(rows),sum(t['gt10']for t in rows))
inputs()
