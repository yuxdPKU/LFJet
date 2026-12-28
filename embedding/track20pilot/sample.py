#!/usr/bin/env python3
"""Paired BC0 probes in three orientations. Run only on verified host records."""
from pathlib import Path
import sys,csv,os,random,json,math,hashlib,subprocess,tempfile,shutil
from launch import base,launch
up=base.parent.parent/"MyFork/analysis/TrkEmbedding"
ref="da9d6bfcd9981aaf9417dc6cf37882bd02268a70"
b=up/"emb"
sync=base/"out/jet_sync_79516_0nfmwuy_"
def prepare(root,hosts,index):
    os.umask(0o077)
    assert subprocess.check_output(['git','-C',up,'rev-parse','HEAD'],text=True).strip()==ref
    assert not subprocess.check_output(['git','-C',up,'status','--porcelain','--','.',])
    root.mkdir()
    (root/'common').mkdir()
    for key in ('fwd79529_static_2026p007.root','shift_table_79516_2026p007.txt','tpc_shift_table_79516_2026p007.txt'):
        (root/'common'/key).symlink_to(root.parent/'common'/key)
    assert 0<len(hosts)<=64 and all(int(h['slot'])==i and int(h['batch'])==index for i,h in enumerate(hosts))
    for h in hosts:
        h.update(pc_plus_phi=h['pc_plus'],pc_minus_phi=h['pc_minus'],pt=h['jet_pt'],gl1_scaled=h['scaled_gl1'],combined_entry=h['raw_entry'])
    with (root/'common/selected.csv').open('x') as f:
        wr=csv.DictWriter(f,list(hosts[0]));wr.writeheader();wr.writerows(hosts)
    print("Verified vertices",len(hosts),flush=True)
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
    repl(49,'truncated','    // Proper flight distance comes from the paired truncated exponential plan.')
    repl(50,'ctmax','    const double ptr=-std::expm1(-4.5*m_m/(pt*m_ctau));')
    repl(56,'ct2 =','    const double st=std::sqrt(1-ct2*ct2);')
    repl(66,'private:', ' private: std::ifstream m_plan;')
    src='\n'.join(gen[10:])+'\n'
    # Draw once per host. Reuse pT, angular offsets and two-body directions between species.
    rng=random.Random(795290700+index)
    edges=[.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.]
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
            shared=Path('/sphenix/tg/tg01/hf/yezhenyu/embedding/20261213/TrkEmbedding/emb')
            for file in [shared/'code/TpcG4Shift.h',shared/'v2l/code/sim1_v2l.C',shared/'code/SiG4Shift.h',shared/'code/G4Setup_sPHENIX.C',shared/'code/VtxSetter.h']:shutil.copy(file,d)
            (d/'V0DecayGen.h').write_text(src)
            # SIMV0LXY enables the V0 branch in sim1_v2l.C. The plan uses Lxy <= 4.5 cm and saves the conditional probability.
            (d/'simulate.sh').write_text(f'''#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null || exit 1
set -e
unset SIMPYTHIA SIMDST SIMDST2
export EMBSYS=pp SIMRUN=79529 SIMTPCSHIFT="$PWD/../common/tpc_shift_table_79516_2026p007.txt" SIMDIST=1 SIMDISTFILE="$PWD/../common/fwd79529_static_2026p007.root" SIMONLY={pid}
export SIMV0SIDE="$PWD/truth.txt" SIMSHIFT="$PWD/../common/shift_table_79516_2026p007.txt" SIMV0LXY=0 SIMPTMIN=0.5 SIMPTMAX=5
root.exe -l -b -q 'sim1_v2l.C({len(hosts)},"sim.root",{79529000+index*10+len(tasks)})' >sim.log 2>&1
grep -q 'SIM1 done' sim.log
test "$(wc -l < truth.txt)" -eq {len(hosts)}
test -s sim.root
touch simulate.ok
''')
    (root/'plan.json').write_text(json.dumps(allplans,indent=1))
    (root/'tasks.json').write_text(json.dumps(tasks))
    (root/'common/metadata.json').write_text(json.dumps(dict(source=ref,seed=795290700+index,edges=edges,
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'common').iterdir()}),indent=2))
    print("tasks",tasks,"probes",len(allplans),"above_4p5",sum(p["lxy"]>4.5 for p in allplans))
    return root,tasks
if __name__=='__main__':
    from study import root,read,cases
    table=read(cases)
    info={}
    for seg in sorted({int(h['segment']) for h in table}):
        p=root/f's{seg:05d}'
        assert (p/'vertex.ok').exists(),p
        for row in json.loads((p/'targets.json').read_text()):
            assert row['event'] not in info
            info[row['event']]=row
    assert len(info)==268
    jobs=[]
    for i in range(6):
        hosts=[info[h['event']]for h in table if int(h['batch'])==i]
        out,names=prepare(root/f'b{i:02d}',hosts,i)
        jobs.extend([out.name+'/'+name for name in names])
    assert len(jobs)==54
    if '--run' in sys.argv:
        launch(root,'simulate',jobs)
