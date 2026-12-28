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
t0=time.time()
with P(__file__).with_name('allocation.csv').open()as g:runs=[int(h['run'])for h in csv.DictReader(g)]
for run in runs[int(sys.argv[1])::int(sys.argv[2])]:
    raw=out/f'sample_{run}.csv'
    for i in range(270):
        if raw.exists():break
        time.sleep(2)
    with raw.open()as f: hosts={r['event']:r for r in csv.DictReader(f)}
    kfile=out/f'event_{run}.txt'
    kfile.write_text(''.join(s+'\n'for s in hosts))
    target=out/f'pv_{run}.csv'
    temp=target.with_suffix('.tmp')
    if not target.exists():
        R.read_track20_pv(str(merge/f'all_vertex_qa_{run}.root'),str(kfile),run,str(temp))
        with temp.open()as f:
            vv=list(csv.DictReader(f))
            assert len(vv)==len(hosts)
            assert all(abs(float(z['z'])-float(hosts[z['event']]['jet_z']))<1.e-4 for z in vv)
        temp.replace(target)
    print(run,len(hosts),round(time.time()-t0,2),flush=True)

