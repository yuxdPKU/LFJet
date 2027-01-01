#!/usr/bin/env python3
"""Paired raw ROOT input benchmark. Does not unpack hits, run tracking or change cuts."""
import resource
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
import ROOT as R
import csv,json,os,time,sys,statistics,collections,tempfile,random
from pathlib import Path
os.umask(0o077)
pool=Path(sys.argv[1]);src=pool/'io20_d9e8zoxf'
out=Path(tempfile.mkdtemp(prefix='raw_io_',dir=src))
print(out,flush=True)
R.gROOT.SetBatch(True)
for name in ('libg4dst','libffarawobjects'):assert R.gSystem.Load(name)>=0
R.gErrorIgnoreLevel=R.kError
assert R.gInterpreter.Declare(r"""
#include <TTree.h>
#include <TFile.h>
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <ffarawobjects/InttRawHitContainer.h>
#include <ffarawobjects/InttRawHit.h>
#include <stdexcept>
#include <vector>
#include <cstdint>
std::vector<unsigned long long> readWindows(TTree* t,const std::vector<int>& targets,int mode){
 using U=unsigned long long;
 std::vector<U> out;
 int n=t->GetEntries();
 std::vector<int> fetch(n,0);
 for(auto s:targets){
  for(int j=std::max(0,s-30);j<s;j++)fetch.at(j)=std::max(fetch.at(j),1);
  fetch.at(s)=2;
 }
 t->SetCacheSize(0);
 TObject *eh=nullptr,*gl=nullptr,*hit[8]={};
 t->SetBranchStatus("*",1);bool all=true;
 if(t->SetBranchAddress("DST#EventHeader",&eh)<0||t->SetBranchAddress("DST#GL1#GL1RAWHIT",&gl)<0)throw std::runtime_error("header");
 for(int k=0;k<8;k++){
  auto key="DST#INTT#INTTRAWHIT_"+std::to_string(k);
  if(t->SetBranchAddress(key.c_str(),&hit[k])<0)throw std::runtime_error("INTT");
 }
 for(int i=0;i<n;i++){
  if(mode!=0&&!fetch[i])continue;
  bool full=mode<2||fetch[i]==2;
  if(all!=full){
   t->SetBranchStatus("*",full?1:0);
   if(!full){t->SetBranchStatus("DST#EventHeader*",1);t->SetBranchStatus("DST#GL1*",1);t->SetBranchStatus("DST#INTT*",1);t->SetBranchStatus("*Sync*",1);}
   all=full;
  }
  if(t->GetEntry(i)<=0)throw std::runtime_error("entry read");
  if(!fetch[i])continue;
  auto *e=dynamic_cast<EventHeader*>(eh);auto *g=dynamic_cast<Gl1Packet*>(gl);
  if(!e||!g||e->get_RunNumber()!=79516)throw std::runtime_error("identity");
  U h=14695981039346656037ULL;
  auto add=[&](U v){h^=v; h*=1099511628211ULL;};
  for(int k=0;k<8;k++){
   auto *p=dynamic_cast<InttRawHitContainer*>(hit[k]);
   if(!p)throw std::runtime_error("missing INTT");
   add(k); add(p->get_nhits());
   for(unsigned int j=0;j<p->get_nhits();j++){
    auto *v=p->get_hit(j);
    add(v->get_bco());add(v->get_packetid());add(v->get_fee());add(v->get_chip_id());
    add(v->get_channel_id());add(v->get_adc());add(v->get_FPHX_BCO());
   }
  }
  out.push_back(i);out.push_back(e->get_EvtSequence());out.push_back(g->getBCO());out.push_back(g->lValue(0,"ScaledVector"));out.push_back(h);
 }
 t->ResetBranchAddresses();return out;
}
""")
raw=json.loads((pool.parent/'jet_sync_79516_0nfmwuy_/sync.json').read_text())["combined"]
groups=collections.defaultdict(list)
with open(src/'cases.csv') as f:
 for x in csv.DictReader(f):groups[int(x['segment'])].append(x)
with open(src/'basket_footprint.csv') as f: pred={int(x['segment']):x for x in csv.DictReader(f)}
rows=[];perm=[(0,1,2),(1,2,0),(2,0,1),(0,2,1),(1,0,2),(2,1,0)]
with open(out/'metrics.csv','x') as fout:
 for j,(s,host)in enumerate(groups.items()):
  audit=[]
  line=dict(segment=s,n=len(host),order=''.join(map(str,perm[j%6])))
  for mode in perm[j%6]:
   path=raw.replace('-00000.root',f'-{s:05d}.root')
   wall=time.monotonic();cpu=time.process_time()
   f=R.TFile.Open(path)
   assert f and not f.IsZombie()
   t=f.Get('T')
   b0=f.GetBytesRead();nc=f.GetReadCalls()
   res=list(R.readWindows(t,[int(h['raw_entry'])for h in host],mode))
   size=f.GetBytesRead()-b0
   ncall=f.GetReadCalls()-nc
   f.Close()
   sec=time.monotonic()-wall;cp=time.process_time()-cpu
   name=['full','windows','split'][mode]
   assert size>=int(pred[s][name[:-1]+'_bytes' if mode==1 else name+'_bytes'])*.98,(s,name,size)
   for field,v in [('bytes',size),('reads',ncall),('wall_s',round(sec,4)),('cpu_s',round(cp,4))]:line[name+'_'+field]=v
   rec={r[0]:r[1:]for r in [res[i:i+5] for i in range(0,len(res),5)]}
   assert len(rec)==int(pred[s]['history_and_hosts'])
   for h in host:
    assert rec[int(h['raw_entry'])][:3]==[int(h[k])for k in ['event','bco','scaled_gl1']]
   audit.append(rec)
  assert audit[0]==audit[1]==audit[2]
  line['checked_entries']=len(audit[0])
  if not rows:
   writer=csv.DictWriter(fout,list(line));writer.writeheader()
  rows.append(line);writer.writerow(line);fout.flush()
  print('ok',j+1,s,[line[k+'_wall_s']for k in ['full','windows','split']],flush=True)
total={k:sum(v[k]for v in rows)for k in rows[0]if k not in ('segment','order')}
print(total)
(out/'totals.json').write_text(json.dumps(total))
