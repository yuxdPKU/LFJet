#!/usr/bin/env python3
"""Validate KFParticle and histogram parity against the no-NN reference."""
import ROOT,json,math,sys,os
from pathlib import Path
from collections import Counter,defaultdict
ROOT.gROOT.SetBatch(True)
wd=Path(sys.argv[1]).resolve()
rep=json.loads((wd/'comparison.json').read_text())
summary=[]
for row in rep:
 tag=row['tag'];lane=row['lane']
 inputfile=Path(row['reference'])
 tagdir=inputfile.parent
 dst=wd/(tag+'_'+lane+'.root')
 outs=[]
 for version in ['', 'u']:
  ref=tagdir/('eff3t'+lane+version+'_'+tag+'.root')
  if not ref.exists():continue
  a=ROOT.TFile.Open(str(ref));b=ROOT.TFile.Open(str(dst))
  n=0;bad=[];counts=[]
  for k in b.GetListOfKeys():
   if not k.GetClassName().startswith(('TH1','TH2')):continue
   key=k.GetName();h=b.Get(key);g=a.Get(key)
   if not g:continue
   n+=1
   axes=lambda h:[(a.GetNbins(),[a.GetBinLowEdge(i)for i in range(1,a.GetNbins()+2)])for a in ([h.GetXaxis()] if h.GetDimension()==1 else [h.GetXaxis(),h.GetYaxis()])]
   if h.GetEntries()!=g.GetEntries() or axes(h)!=axes(g) or h.GetNcells()!=g.GetNcells() or any(h.GetBinContent(i)!=g.GetBinContent(i) or h.GetBinError(i)!=g.GetBinError(i) for i in range(h.GetNcells())):bad.append(key)
   if key.endswith('vspT') and max(h.GetEntries(),g.GetEntries())>0:counts.append([key,g.GetEntries(),h.GetEntries()])
  a.Close();b.Close()
  outs.append([version or 'normal',n,len(bad),counts])
 print(tag,lane,'hist',outs,flush=True)
 summary.append(dict(tag=tag,lane=lane,stats=outs))
 if lane=='0':
  for k in ['pipi','ppi']:
   forests=[]
   for file in [wd/tag/f'kfp_{k}_{tag}.root',tagdir/f'kfp_{k}_{tag}.root',tagdir/f'kfpu_{k}_{tag}.root']:
    f=ROOT.TFile.Open(str(file))
    tree=f.Get('DecayTree')
    record=defaultdict(list)
    for row in tree:
     ids=tuple(sorted([int(row.track_1_track_ID),int(row.track_2_track_ID)]))
     record[(int(row.eventNumber),ids)].append(tuple([float(getattr(row,('K_S0'if k=='pipi'else 'Lambda0')+'_'+key)) for key in ['mass','pT','pseudorapidity','phi']]))
    forests.append(sorted((key,sorted(r)) for key,r in record.items()))
    f.Close()
   print(tag,k,'new/main/u unique ID pairs',*[len(v) for v in forests], 'id+kinematics equality',forests[0]==forests[1],forests[0]==forests[2],flush=True)
   summary[-1][k]=dict(rows=[len(m)for m in forests],matches_main=forests[0]==forests[1],matches_u=forests[0]==forests[2])
print('Compared all replay groups')
(wd/'variant_comparison.json').write_text(json.dumps(summary,indent=2))
assert len(summary)==6
for row in summary:
    assert len(row["stats"])==2
    assert row['stats'][1][:3]==['u',138,0],row
    for k in ('pipi','ppi'):
        if k in row:assert row[k]["matches_u"]
print('Verified the no-NN variant for all matched-key histograms and KFP event/track pairs.')
