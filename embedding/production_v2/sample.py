#!/usr/bin/env python3
"""Paired BC0 probes for assigned cones. Run only on verified host records."""
from pathlib import Path
import sys,csv,os,random,json,math,hashlib,subprocess,tempfile,shutil
from study import cfg,ref
def prepare(root,hosts,index):
    root.mkdir()
    (root/'common').mkdir()
    assert 0<len(hosts)<=64 and all(int(h['slot'])==i and int(h['batch'])==index for i,h in enumerate(hosts))
    for h in hosts:
        h.update(pc_plus_phi=h['pc_plus'],pc_minus_phi=h['pc_minus'],pt=h['jet_pt'],gl1_scaled=h['scaled_gl1'],combined_entry=h['raw_entry'])
    with (root/'common/selected.csv').open('x') as f:
        wr=csv.DictWriter(f,list(hosts[0]));wr.writeheader();wr.writerows(hosts)
    print("Verified vertices",len(hosts),flush=True)
    # Only replace the generator's sampling. Keep its decay kinematics, side record and Geant4 injection.
    src=(ref/'V0DecayGen.h').read_text()
    # Draw once per host. Reuse pT, angular offsets and two-body directions between species.
    rng=random.Random(cfg['seed'])
    edges=[.3,.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.,6.]
    order=[int(h['truth_bin'])for h in hosts]
    draw=[]
    for j,h in zip(order,hosts):
        assert int(h['bc'])==0 and abs(float(h['z']))<10 and float(h['pt'])>5 and abs(float(h['eta']))<=.7
        assert int(h['gl1_scaled']) & sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
        r=.4*math.sqrt(rng.random());theta=rng.uniform(0,2*math.pi)
        draw.append(dict(bin=j,pt=rng.uniform(edges[j],edges[j+1]),deta=r*math.cos(theta),dphi=r*math.sin(theta),
                         costheta=rng.uniform(-1,1),psi=rng.uniform(-math.pi,math.pi)))
    tasks=[];allplans=[]
    for sp,pid,m,life in [('KS',310,.497611,2.6844),('L',3122,1.115683,7.89),('AL',-3122,1.115683,7.89)]:
        probs=[-math.expm1(-4.5*m/(v['pt']*life))for v in draw]
        times=[-life*math.log1p(-rng.random()*prob) for prob in probs]
        for cone,axis,ang in [('JC','phi',0),('PCp','pc_plus_phi',math.pi/2),('PCm','pc_minus_phi',-math.pi/2)]:
            if sp+'_'+cone not in cfg['tasks']:continue
            name=sp+'_'+cone;tasks.append(name);d=root/name;d.mkdir()
            with (d/'plan.txt').open('w') as f:
                for i,(h,z,ct) in enumerate(zip(hosts,draw,times)):
                    eta=float(h['eta'])+z['deta']
                    phi=math.remainder(float(h['phi'])+z['dphi']+ang,2*math.pi)
                    dr=math.hypot(eta-float(h["eta"]),math.remainder(phi-float(h[axis]),2*math.pi))
                    assert abs(eta)<1.1 and dr<.4 and abs(dr-math.hypot(z['deta'],z['dphi']))<1e-12
                    print(i,h['event'],h['x'],h['y'],h['z'],z['pt'],eta,phi,ct,z['costheta'],z['psi']+ang,file=f)
                    allplans.append(dict(task=name,slot=i,event=int(h['event']),segment=int(h['segment']),entry=int(h['combined_entry']),bco=int(h['bco']),
                           pid=pid,pshort=probs[i],eta=eta,phi=phi,dr=dr,ct=ct,lxy=ct*z['pt']/m,rotation=ang,**z))
            for name0 in ('sim1_v2l.C','DDecayGen3.h','TpcG4Shift.h','SiG4Shift.h','G4Setup_sPHENIX.C','VtxSetter.h'):shutil.copyfile(ref/name0,d/name0)
            (d/'V0DecayGen.h').write_text(src)
            # SIMV0LXY enables the V0 branch in sim1_v2l.C. The plan uses Lxy <= 4.5 cm and saves the conditional probability.
            (d/'simulate.sh').write_text(f'''#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null || exit 1
set -e
unset SIMPYTHIA SIMDST SIMDST2
export EMBSYS=pp SIMRUN={cfg['run']} SIMTPCSHIFT="{cfg['tpc']}" SIMDIST=1 SIMDISTFILE="{cfg['map']}" SIMONLY={pid}
export SIMV0SIDE="$PWD/truth.txt" SIMSHIFT="{cfg['si']}" SIMV0LXY=0 SIMPTMIN=0.3 SIMPTMAX=6
root.exe -l -b -q 'sim1_v2l.C({len(hosts)},"sim.root",{cfg['g4seed']+len(tasks)})' >sim.log 2>&1
grep -q 'SIM1 done' sim.log
test "$(wc -l < truth.txt)" -eq {len(hosts)}
test -s sim.root
touch simulate.ok
''')
    assert set(tasks)==set(cfg['tasks'])
    (root/'plan.json').write_text(json.dumps(allplans,indent=1))
    (root/'tasks.json').write_text(json.dumps(tasks))
    (root/'common/metadata.json').write_text(json.dumps(dict(source=str(ref),seed=cfg["seed"],edges=edges,
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'common').iterdir()}),indent=2))
    print("tasks",tasks,"probes",len(allplans),"above_4p5",sum(p["lxy"]>4.5 for p in allplans))
    return root,tasks
