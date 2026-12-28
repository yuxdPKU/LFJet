#!/usr/bin/env python3
"""Paired BC0 probes in three orientations. Run only on verified host records."""
from pathlib import Path
import sys,csv,os,random,json,math,hashlib,subprocess,tempfile,shutil
from launch import base,launch
up=base.parent.parent/"MyFork/analysis/TrkEmbedding"
ref="da9d6bfcd9981aaf9417dc6cf37882bd02268a70"
b=up/"emb"
sync=base/"out/jet_sync_79516_0nfmwuy_"
def prepare():
    os.umask(0o077)
    assert subprocess.check_output(['git','-C',up,'rev-parse','HEAD'],text=True).strip()==ref
    assert not subprocess.check_output(['git','-C',up,'status','--porcelain','--','.',])
    with (sync/'hosts_79516_00000.csv').open() as f: hosts=list(csv.DictReader(f))
    assert len(hosts)==len({h['event'] for h in hosts})==18
    assert sum(int(h["bit12"]) for h in hosts)==9
    root=Path(tempfile.mkdtemp(prefix='jet_cones_',dir=base/'out'))
    print(root,flush=True)
    (root/'common').mkdir()
    for item in ['mask/tpcdead_79516.txt','lut/fwd79516_static.root','shift/shift_table_79516.txt']:
        shutil.copy(b/item,root/'common')
    assert len(set((root/'common/tpcdead_79516.txt').read_bytes().splitlines()))==21138
    for item in sync.glob('*'):
        if item.is_file():shutil.copy(item,root/'common')
    # Only replace the generator's sampling. Keep its decay kinematics, side record and Geant4 injection.
    gen=(b/'v2l/code/V0DecayGen.h').read_text().splitlines()
    def repl(i,expect,text):
        assert expect in gen[i-1],(i,gen[i-1]);gen[i-1]=text
    repl(33,'flat in y','    m_plan.open("plan.txt"); m_side.precision(16); if(!m_plan||!m_side) gSystem->Exit(10); }')
    repl(40,'Gaus','    int index,seq,ok=1; double x0,y0,z0,pt,eta,phi,ct,ct2,ph;')
    repl(41,'m_v.size','    if(!(m_plan>>index>>seq>>x0>>y0>>z0>>pt>>eta>>phi>>ct>>ct2>>ph)||index!=int(m_i))gSystem->Exit(11); ++m_nset;')
    repl(42,'m_rnd.Uniform','    std::cout<<"PROBE "<<index<<" "<<seq<<" "<<m_pid<<std::endl;')
    repl(43,'const double mt','')
    repl(44,'TLorentzVector V','    TLorentzVector V; V.SetPtEtaPhiM(pt,eta,phi,m_m);')
    repl(49,'truncated','    // Proper flight distance comes from the paired full-lifetime plan.')
    repl(50,'ctmax','    const double ptr=1.;')
    repl(56,'ct2 =','    const double st=std::sqrt(1-ct2*ct2);')
    repl(66,'private:', ' private: std::ifstream m_plan;')
    src='\n'.join(gen[10:])+'\n'
    # Draw once per host. Reuse pT, angular offsets and two-body directions between species.
    rng=random.Random(795160021)
    edges=[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]
    order=list(range(8))*2+[0,1];rng.shuffle(order)
    draw=[]
    for j,h in zip(order,hosts):
        assert int(h['bc'])==0 and abs(float(h['z']))<10 and float(h['pt'])>5 and abs(float(h['eta']))<=.7
        assert int(h['gl1_scaled']) & sum(1<<i for i in (12,15,20,21,22,23,32,33,34))
        r=.4*math.sqrt(rng.random());theta=rng.uniform(0,2*math.pi)
        draw.append(dict(bin=j,pt=rng.uniform(edges[j],edges[j+1]),deta=r*math.cos(theta),dphi=r*math.sin(theta),
                         costheta=rng.uniform(-1,1),psi=rng.uniform(-math.pi,math.pi)))
    tasks=[];allplans=[]
    for sp,pid,m,life in [('KS',310,.497611,2.6844),('L',3122,1.115683,7.89),('AL',-3122,1.115683,7.89)]:
        times=[-life*math.log1p(-rng.random()) for h in hosts]
        for cone,axis,ang in [('JC','phi',0),('PCp','pc_plus_phi',math.pi/2),('PCm','pc_minus_phi',-math.pi/2)]:
            name=sp+'_'+cone;tasks.append(name);d=root/name;d.mkdir()
            with (d/'plan.txt').open('w') as f:
                for i,(h,z,ct) in enumerate(zip(hosts,draw,times)):
                    eta=float(h['eta'])+z['deta']
                    phi=math.remainder(float(h['phi'])+z['dphi']+ang,2*math.pi)
                    dr=math.hypot(eta-float(h["eta"]),math.remainder(phi-float(h[axis]),2*math.pi))
                    assert abs(eta)<1.1 and dr<.4 and abs(dr-math.hypot(z['deta'],z['dphi']))<1e-12
                    print(i,h['event'],h['x'],h['y'],h['z'],z['pt'],eta,phi,ct,z['costheta'],z['psi']+ang,file=f)
                    allplans.append(dict(task=name,slot=i,event=int(h['event']),entry=int(h['combined_entry']),bco=int(h['bco']),
                           pid=pid,eta=eta,phi=phi,dr=dr,ct=ct,lxy=ct*z['pt']/m,rotation=ang,**z))
            for file in [b/'v2l/code/sim1_v2l.C',b/'code/SiG4Shift.h',b/'code/G4Setup_sPHENIX.C',b/'code/VtxSetter.h']:shutil.copy(file,d)
            (d/'V0DecayGen.h').write_text(src)
            # SIMV0LXY enables the V0 branch in sim1_v2l.C. This adapter draws the full lifetime.
            (d/'simulate.sh').write_text(f'''#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 1
set -e
unset SIMPYTHIA SIMDST SIMDST2
export SIMRUN=79516 SIMDIST=1 SIMDISTFILE="$PWD/../common/fwd79516_static.root" SIMONLY={pid}
export SIMV0SIDE="$PWD/truth.txt" SIMSHIFT="$PWD/../common/shift_table_79516.txt" SIMV0LXY=0 SIMPTMIN=0.5 SIMPTMAX=5
root.exe -l -b -q 'sim1_v2l.C(18,"sim.root",{79516000+len(tasks)})' >sim.log 2>&1
grep -q 'SIM1 done' sim.log
test "$(wc -l < truth.txt)" -eq 18
test -s sim.root
touch simulate.ok
''')
    (root/'plan.json').write_text(json.dumps(allplans,indent=1))
    (root/'tasks.json').write_text(json.dumps(tasks))
    (root/'common/metadata.json').write_text(json.dumps(dict(source=ref,seed=795160021,edges=edges,
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'common').iterdir()}),indent=2))
    print("tasks",tasks,"probes",len(allplans),"above_4p5",sum(p["lxy"]>4.5 for p in allplans))
    return root,tasks
if __name__=="__main__":
    out,tasks=prepare()
    if '--run' in sys.argv:launch(out,'simulate',tasks)
