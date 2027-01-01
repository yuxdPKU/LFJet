#!/usr/bin/env python3
"""Count distinct compressed ROOT baskets for the Run 79516 sparse-input test.
Reads tree metadata only. No physics, reprocessing, changes to input files or submission.
"""
import ROOT as R
import json,sys,csv,hashlib,os,collections,tempfile
from pathlib import Path
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
os.umask(0o077)
pool=Path(sys.argv[1]).resolve()
dest=Path(tempfile.mkdtemp(prefix="io20_", dir=pool))
print("output",dest,flush=True)
selected=[1098,2336,2652,3910,5657,6926,9236,12948,13006,13474,15412,18731,19835,21569,22998,28206,28599,35261,36768,37442]
cfg=json.loads((pool.parent/'jet_sync_79516_0nfmwuy_/sync.json').read_text())
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
hosts={int(r['event']):r for r in read(pool/'candidates.csv')}
keys=read(pool/'keys_b2bjimmn/inputs.csv')
byseg=collections.defaultdict(list)
for r in keys:
    h=hosts[int(r['event'])]
    assert r['verified']=='1' and r['segment']==h['block_hint']
    byseg[int(r['segment'])].append({**h,**r})
assert len(keys)==2000 and len(byseg)==869
def intervals(rows):
    ranges=[]
    for end in sorted(int(r['raw_entry']) for r in rows):
        start=max(0,end-30)
        if ranges and start<=ranges[-1][1]+1:ranges[-1][1]=end
        else:ranges.append([start,end])
    return ranges
nw=sum(sum(b-a+1 for a,b in intervals(y))for y in byseg.values())
assert nw==59227
print('Full population',len(keys),len(byseg),nw)
assert R.gInterpreter.Declare(r"""
#include <TTree.h>
#include <TBranch.h>
#include <TFile.h>
#include <vector>
#include <string>
#include <algorithm>
#include <stdexcept>
std::vector<long long> countIO(TTree *t, const std::vector<int> &targets) {
 std::vector<long long> out(8,0);
 auto n=t->GetEntries();out[0]=n;
 std::vector<long long> prefix(n+1,0), history(n+1,0);
 for (int s:targets){
   if (s<0||s>=n) throw std::runtime_error("out-of-range entry");
   prefix[s+1]=1;
   for (int j=std::max(0,s-30);j<=s;++j) history[j+1]=1;
 }
 for(int j=1;j<=n;++j){prefix[j]+=prefix[j-1];history[j]+=history[j-1];}
 out[1]=prefix[n];out[2]=history[n];
 auto scan = [&](auto &self,TBranch *b)->void{
   for(auto *p:*b->GetListOfBranches())self(self,(TBranch*)p);
   std::string name=b->GetName();
   bool in= name.find("INTT")!=std::string::npos;
   bool metadata=in || name.find("EventHeader")!=std::string::npos || name.find("GL1")!=std::string::npos || name.find("Sync")!=std::string::npos;
   auto *entry=b->GetBasketEntry();auto *size=b->GetBasketBytes();
   long long last=n;
   for(int i=b->GetMaxBaskets()-1;i>=0;--i) {
     if (b->GetBasketSeek(i)<=0 || size[i]<=0)continue;
     auto head=entry[i];
     if(head<0 || head>=last || last>n)throw std::runtime_error("bad basket span");
     bool any=prefix[last]>prefix[head], hs=history[last]>history[head];
     out[3]+=size[i]; if(hs)out[4]+=size[i];if(any || (hs&&metadata))out[5]+=size[i];if(any)out[6]+=size[i];if(in)out[7]+=size[i];
     last=head;
   }
 };
 for(auto *b:*t->GetListOfBranches())scan(scan,(TBranch*)b);
 return out;
}
""")
def write(fn,rows):
    with (dest/fn).open('w')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
metrics=[];subset=[]
for s in selected:
    rr=sorted(byseg[s],key=lambda v:int(v['raw_entry']))
    subset.extend(rr)
    file=cfg["combined"].replace("-00000.root",f"-{s:05d}.root")
    f=R.TFile.Open(file)
    assert f and not f.IsZombie()
    t=f.Get('T')
    if not metrics: print("INTT branches",[z.GetName() for z in t.GetListOfBranches() if 'INTT' in z.GetName()][:10],flush=True)
    result=list(map(int,R.countIO(t,[int(v['raw_entry']) for v in rr])))
    n,h,b,full,bwindow,bsplit,btarget,bintt=result
    assert h==len(rr) and b==sum(e-k+1 for k,e in intervals(rr))
    assert full>=bwindow>=bsplit>=btarget>0 and bintt>0
    assert abs(full-t.GetZipBytes())<max(1,full*.0001),(s,full,t.GetZipBytes())
    metric=dict(segment=s,entries=n,hosts=h,gt10=sum(int(v["gt10"]) for v in rr),history_and_hosts=b,n_windows=len(intervals(rr)),earliest=int(rr[0]['raw_entry']),latest=int(rr[-1]['raw_entry']),full_bytes=full,window_bytes=bwindow,split_bytes=bsplit,targets_only_bytes=btarget,intt_bytes=bintt,calo_offset=s%100)
    metrics.append(metric)
    f.Close()
write("cases.csv",subset)
write("basket_footprint.csv",metrics)
print(json.dumps({k:sum(r[k]for r in metrics)for k in metrics[0]}))
print('Per-segment fraction',[(s['segment'],round(s['split_bytes']/s['full_bytes'],3))for s in metrics])
