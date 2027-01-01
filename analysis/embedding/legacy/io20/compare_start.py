from study import *
import ROOT as R
R.gROOT.SetBatch(True)
R.gErrorIgnoreLevel=R.kError
from collections import Counter
r=root/'reco'
def cand(p):
 values=[]
 for ch in ('pipi','ppi'):
    files=list((p/(ch+'_reco')).glob('*.root'))
    for x in files:
        f=R.TFile.Open(str(x))
        assert f and not f.IsZombie()
        t=f.Get("DecayTree")
        mom='Lambda0' if ch=='ppi'else'K_S0'
        for h in t:
            values.append([ch,int(h.eventNumber),sorted([int(h.track_1_track_ID),int(h.track_2_track_ID)]),float(getattr(h,mom+'_mass')),float(getattr(h,mom+'_pT')),float(getattr(h,mom+'_phi')),float(getattr(h,mom+'_pseudorapidity'))])
        f.Close()
 return sorted(values)
for s in ['18731']:
 ref=r/('A_s'+s+'_L_PCp')
 for m in 'BC':
    main=r/(m+'_s'+s+'_L_PCp')
    test=r/'init_test'/main.name
    for path in (main,test):
        print(path.name,'init',path==test,'equal to A',{q:compare for q in ['merge','hit_keys','tracks','tracked','acts','selected_pv'] for compare in [(path/(q+'.csv')).read_bytes()==(ref/(q+'.csv')).read_bytes()]},'kfp',cand(ref)==cand(path),'n',len(cand(path)))
        print(cand(path)[:2])
