#!/usr/bin/env python3
"""Independently check raw Kshort matches. Run trace_selection.py on the session first."""
import ROOT,json,math,sys,csv
from pathlib import Path
ROOT.gROOT.SetBatch(True)
d=Path(sys.argv[1]).resolve()
if __name__=='__main__':
 prod=next((d/'products').glob('w*'))
 truth={k:[list(map(float,l.split())) for l in (prod/('side'+k+'_'+prod.name+'.txt')).read_text().splitlines()] for k in ['0','x']}
 ev={int(i['seq']):i for i in csv.DictReader(open(d/'events.csv'))}
 diag=json.load(open(d/'daughter_diagnostics.json'))
 ks=ROOT.TFile.Open(str(prod/('kfp_pipi_'+prod.name+'.root')))
 tree=ks.Get("DecayTree")
 matches=[]
 for raw in tree:
  seq=int(raw.eventNumber); entry=ev[seq]; idx=int(entry['slot'])
  for k in ['0','x']:
   if not (int(entry['fid_'+k]) and int(entry['valid_'+k])): continue
   tr=truth[k][idx]
   v=[]
   for j in [1,2]:
    g=lambda a:tree.GetBranch('track_'+str(j)+'_'+a).GetListOfLeaves().At(0).GetValue()
    charge=int(g('charge'))
    off=15 if tr[15]*charge>0 else 19
    x,y,z=tr[off+1:off+4];pt=math.hypot(x,y)
    v.append(dict(pt=round(g('pT'),7),id=int(g('track_ID')),bc=int(g('bunch_crossing')),q=charge,deta=round(abs(g('pseudorapidity')-math.asinh(z/pt)),7),dphi=round(abs(math.remainder(g('phi')-math.atan2(y,x),2*math.pi)),7),dpt=round(abs(g('pT')/pt-1),7),mv=int(g('MVTX_nHits')),it=int(g('INTT_nHits')),tpc=int(g('TPC_nHits'))))
   if v[0]['q']*v[1]['q']<0 and v[0]['id']!=v[1]['id'] and all(q['deta']<.03 and q['dphi']<.03 and q['dpt']<.15 for q in v):
    matches.append(dict(seq=seq,slot=idx,crossing=0 if k=='0' else int(entry['xing']),lane=k,true_pt=float(entry['pt_'+k]),reco_pt=round(raw.K_S0_pT,6),mass=round(raw.K_S0_mass,7),lxy=tr[13],tracks=v))
 print(d.name,'seq',sorted(ev))
 print('probes',[(a['seq'],a['lane'],a['legs'],len(a['pairs_at_target_bc']),len(a['kfp_pairs'])) for a in diag])
 trace=json.loads((d/'selection_check.json').read_text())
 accepted=[]
 for rec in matches:
  ids=sorted(a["id"] for a in rec['tracks'])
  result=[q for q in trace if q['event']==rec['seq'] and sorted(q['ids'])==ids]
  assert len(result)==1,(rec,result)
  rec['failed']=result[0]['failed']
  if not rec['failed']:accepted.append(rec)
  print('KFP matched',rec['seq'],rec['crossing'],ids,rec['mass'],[r['pt'] for r in rec['tracks']],rec['failed'])
 expected=json.loads((d/'audit.json').read_text())
 for lane in ['0','x']:
  assert expected[lane]['num_vtx']==len(set(q['seq'] for q in accepted if q['lane']==lane))
 print('Accepted, by track pair',[i['seq'] for i in accepted])
 (d/'candidate_check.json').write_text(json.dumps(matches,indent=2))
 print('INTT',[(f.read_text(errors='replace').count("Calibration 'INTT_Hotmap' not found"),f.read_text(errors='replace').count('PHG4InttHitReco::InitRun - Hot channel map file')) for f in d.glob('work/s*/log_sim.txt')])
 ks.Close()