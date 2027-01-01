#!/usr/bin/env python3
from study import *
import ROOT as R
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
for lib in ['libffarawobjects','libg4dst','libtrack_io','libcalo_io']:R.gSystem.Load(lib)
assert R.gInterpreter.Declare("""
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <vector>
std::vector<unsigned long long> inspectBG(TTree* t,bool hits){
 TObject *header=nullptr,*gl=nullptr,*tr=nullptr;
 t->SetBranchStatus("*",0);
 t->SetBranchStatus("DST#EventHeader*",1);
 t->SetBranchStatus("DST#GL1#GL1RAWHIT*",1);
 t->SetBranchAddress("DST#EventHeader",&header);
 t->SetBranchAddress("DST#GL1#GL1RAWHIT",&gl);
 if(hits){
 t->SetBranchStatus("DST#TRKR#TRKR_HITSET*",1);t->SetBranchAddress("DST#TRKR#TRKR_HITSET",&tr);
 }
 std::vector<unsigned long long> result;
 for(long i=0;i<t->GetEntries();i++){
 if(t->GetEntry(i)<=0)throw std::runtime_error("No entry");
 auto *g=dynamic_cast<Gl1Packet*>(gl);auto *h=dynamic_cast<EventHeader*>(header);
 if(!h||!g||h->get_RunNumber()!=79516)throw std::runtime_error("Bad headers");
 result.push_back(h->get_EvtSequence());result.push_back(g->getBCO());result.push_back(g->lValue(0,"ScaledVector"));
 if(hits){
 auto *hs=dynamic_cast<TrkrHitSetContainer*>(tr);
 if(!hs||!hs->size()) throw std::runtime_error("Missing hit sets");
 }
 }
 t->ResetBranchAddresses();return result;
}
""")
summary=[]
for s in folders:
    p=root/('snapshot_'+s.name)
    hosts=json.loads((s/'hosts.json').read_text())
    log=(p/'reco.log').read_text(errors='ignore')
    assert 'EMBMERGE2 events 1000 ;' in log and 'TPC dead pads 21138' in log and 'INTT event memory 30' in log
    assert 'PACK status 0' in log and (p/'snapshot.ok').exists()
    for name in ['raw','hits']:
        f=R.TFile.Open(str(p/(name+'.root')))
        assert not f.IsZombie() and not f.TestBit(R.TFile.kRecovered)
        t=f.Get("T");assert t.GetEntries()==len(hosts) and f.Get('T1')
        names=[v.GetName().split('#')[-1] for v in t.GetListOfBranches()]
        assert set(['TOWERS_CEMC','TOWERS_HCALIN','TOWERS_HCALOUT','MbdRawContainer','Sync'])<=set(names)
        if name=='raw':assert sum(v.startswith('TPCRAWHIT') for v in names)==48
        else:assert 'MVTXEVENTHEADER' in names
        vals=list(R.inspectBG(t,name=='hits'))
        for i,h in enumerate(hosts):
            assert vals[3*i:3*i+3]==[int(h[k]) for k in ['event','bco','scaled_gl1']]
        f.Close()
    orig=root/('prep_'+s.name+'_DATA')
    for label in ['merge.csv','hit_keys.csv','masks.dat']:
        assert (p/label).read_bytes()==(orig/label).read_bytes(),(p,label)
    masks=read(p/'merge.csv')
    for v,h in zip(masks,hosts):summary.append(dict(run=79516,segment=h['segment'],event=v['seq'],raw_entry=v['entry'],bco=v['bco'],n_dead=v['intt_dead'],keys=v['mask_keys']))
assert len(summary)==52 and len({s['event']for s in summary})==52
with (root/'verified_masks.csv').open('w')as g:
    wr=csv.DictWriter(g,list(summary[0]));wr.writeheader();wr.writerows(summary)
print('Verified',len(summary),min(int(v['n_dead']) for v in summary),max(int(v['n_dead'])for v in summary),summary[:1])
