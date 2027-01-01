#!/usr/bin/env python3
"""Read one branch over each run, then fetch selected vectors for matched entries only."""
from pathlib import Path as P
import csv,sys,os,time,json
import ROOT as R
R.gROOT.SetBatch(True)
os.umask(0o077)
merge=P('/sphenix/u/xyu3/hftg01/LFJet/run3pp/merge/run3pp_ana591_track20_20261224')
out=merge.parents[2]/'embedding/track20_combined_01/selection'
assert out.name=='selection'and out.is_dir()
assert R.gInterpreter.Declare(r"""
#include <unordered_set>
#include <vector>
#include <sstream>
#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include <iostream>
#include <memory>
#include <iomanip>
#include <stdexcept>
#include <cstring>
void read_track20_pv(const std::string& input, const std::string& kfile, int run_id, const std::string& output) {
  std::ifstream keys(kfile); int e; std::unordered_set<int> wanted; while(keys>>e) wanted.insert(e);
  if(wanted.empty())throw std::runtime_error("empty input");
  std::unique_ptr<TFile> f(TFile::Open(input.c_str(),"READ"));
  if(!f||f->IsZombie()||f->TestBit(TFile::kRecovered))throw std::runtime_error("invalid input "+input);
  auto t=f->Get<TTree>("VertexQA");
  if(!t)throw std::runtime_error("missing VertexQA");
  std::vector<unsigned int> *sk=nullptr,*nt=nullptr;
  std::vector<short>*bc=nullptr;
  std::vector<float> *x=nullptr,*y=nullptr,*z=nullptr;
  int event=-1,run=-1,mode=-1;
  unsigned int key=0;bool passed=false;
  auto addr=[&](const char* name,auto ptr){
    if(t->SetBranchAddress(name,ptr)<0)throw std::runtime_error(name);
    return t->GetBranch(name);
  };
  auto id=addr("event",&event);
  std::vector<TBranch*> cols={addr("passed",&passed),addr("run",&run),addr("mode",&mode),
      addr("selected_svtx_key",&key),addr("svtx_key",&sk),
      addr("svtx_crossing",&bc),addr("svtx_ntracks",&nt),
      addr("svtx_x",&x),addr("svtx_y",&y),addr("svtx_z",&z)};
  std::vector<Long64_t> pos;
  t->SetCacheSize(12000000);
  t->AddBranchToCache("event",true);t->StopCacheLearningPhase();
  for(Long64_t i=0,n=t->GetEntries();i<n;++i){
    if(id->GetEntry(i)<=0)throw std::runtime_error("read failure");
    if(wanted.count(event))pos.push_back(i);
  }
  if(pos.size()!=wanted.size())throw std::runtime_error("count mismatch "+std::to_string(pos.size())+" vs "+std::to_string(wanted.size()));
  t->SetCacheSize(0);
  std::ofstream h(output);h<<std::setprecision(17)<<"event,x,y,z,bc,ntracks,pv_entry,svtx_key\n";
  for(auto i:pos) {
    if(id->GetEntry(i)<=0||!wanted.erase(event))throw std::runtime_error("duplicate event ID");
    for(auto b:cols)if(b->GetEntry(i)<=0)throw std::runtime_error("bad vertex read");
    if(run_id!=run||!passed||mode!=3)throw std::runtime_error("bad run/vertex selection");
    auto j=std::find(sk->begin(),sk->end(),key)-sk->begin();
    if(j>=sk->size()||bc->at(j)!=0||!std::isfinite(x->at(j))||!std::isfinite(y->at(j))||
      !std::isfinite(z->at(j))||std::abs(z->at(j))>=10)throw std::runtime_error("bad vertex");
    h<<event<<","<<x->at(j)<<","<<y->at(j)<<","<<z->at(j)<<","<<bc->at(j)<<","<<nt->at(j)<<","<<i<<","<<key<<"\n";
  }
  if(!wanted.empty()||!h)throw std::runtime_error("incomplete read");
  t->ResetBranchAddresses();
}
""")

from mappings import resolve
import subprocess,random,collections,math
root=out.parent;rep=root/'replacements'
rep.mkdir(exist_ok=True)
rows=list(csv.DictReader((out/'draw.csv').open()))
old=collections.defaultdict(list);used=set()
for h in rows:
 old[h['unit']].append(h);used.add((int(h['run']),int(h['segment'])))
used.update((79529,s)for s in (18154,23269,8802,26299,11791,16967))
groups=collections.defaultdict(list)
for q in csv.DictReader((root/'stripes.csv').open()):
 if q['raw']=='700' and q['unit']!='u00083':
    groups[int(q['run'])].append(q['unit'])
for run in sorted(groups,key=lambda k:min(groups[k])):
    name=rep/f'replace_{run}.csv'
    if name.exists():continue
    rng=random.Random(319502+run)
    f=R.TFile.Open(str(P(__file__).resolve().parent.parent/f'out/track20_count_WK9Uu6/hosts_{run}.root'))
    t=f.Get('hosts');n=t.GetEntries();t.SetEstimate(n+1)
    assert t.Draw('event_id','','goff')==n
    ids=t.GetV1();d=collections.defaultdict(list)
    for i in range(n):d[int(ids[i])//1000].append(i)
    records=[]
    for u in groups[run]:
        orig=old[u]
        for attempt in range(500):
            seg=int(ids[rng.randrange(n)])//1000
            if (run,seg)in used or len(d[seg])<len(orig):continue
            try:cfg=resolve(run,seg)
            except FileNotFoundError:continue
            if subprocess.check_output(['lfs','getstripe','-i',cfg['raw']],text=True,timeout=10).strip()=='700':continue
            break
        else:raise RuntimeError(u)
        used.add((run,seg))
        for prev,j in zip(orig,rng.sample(d[seg],len(orig))):
            assert t.GetEntry(j)>0 and int(t.run_id)==run and t.jet_pt>5 and abs(t.jet_eta)<=.7 and abs(t.reco_zvtx)<10
            r=prev.copy()
            r.update(event=int(t.event_id),segment=seg,source_entry=int(t.source_entry),jet_pt=float(t.jet_pt),eta=float(t.jet_eta),phi=float(t.jet_phi),pc_plus=float(t.pc_plus_phi),pc_minus=float(t.pc_minus_phi),jet_z=float(t.reco_zvtx),gt10=int(t.gt10),trigger_mask=int(t.trigger_mask),host_row=j,jet_index=int(t.jet_index),psu=f'rep_{run}_{seg}',psu_n=len(d[seg]),psu_prob=float(prev['psu_prob'])*len(d[seg])/int(prev['psu_n']))
            records.append(r)
    f.Close()
    raw=rep/f'keys_{run}.txt';raw.write_text(''.join(str(x['event'])+'\n'for x in records))
    v=rep/f'pv_{run}.csv'
    R.read_track20_pv(str(merge/f'all_vertex_qa_{run}.root'),str(raw),run,str(v))
    vertex={int(x['event']):x for x in csv.DictReader(v.open())}
    for x in records:
        assert abs(x['jet_z']-float(vertex[x['event']]['z']))<1.e-4
    with name.open('x')as fp:
        wr=csv.DictWriter(fp,records[0]);wr.writeheader();wr.writerows(records)
    print(run,len(records),flush=True)
