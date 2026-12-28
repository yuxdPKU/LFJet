#!/usr/bin/env python3
"""Validate Run 79516 segment 0 by key, GL1 and BC0 vertex before any injection."""
from pathlib import Path
import math,csv,sys,os,subprocess,json,tempfile,resource
root=Path(__file__).resolve().parent
def scan(folder,work,out,*restarts):
    import ROOT as R
    R.gROOT.SetBatch(True)
    R.gSystem.Load("libffarawobjects")
    R.gSystem.Load("libg4dst")
    assert R.gInterpreter.Declare("""
    #include <ffaobjects/EventHeader.h>
    #include <ffarawobjects/Gl1Packet.h>
    #include <vector>
    std::vector<unsigned long long> readJetKeys(TTree* t) {
      TObject *header=nullptr,*gl1=nullptr;
      t->SetBranchStatus("*",0);
      t->SetBranchStatus("DST#EventHeader*",1);
      t->SetBranchStatus("DST#GL1#GL1RAWHIT*",1);
      t->SetBranchAddress("DST#EventHeader",&header);
      t->SetBranchAddress("DST#GL1#GL1RAWHIT",&gl1);
      std::vector<unsigned long long> out;
      for(long long j=0;j<t->GetEntries();++j) {
        if(t->GetEntry(j)<=0)throw std::runtime_error("Missing entry");
        auto *e=dynamic_cast<EventHeader*>(header);
        auto *g=dynamic_cast<Gl1Packet*>(gl1);
        if(!e||!g)throw std::runtime_error("Missing EventHeader or GL1");
        out.push_back(e->get_RunNumber());out.push_back(e->get_EvtSequence());
        out.push_back(g->getBCO());out.push_back(g->lValue(0,"ScaledVector"));
      }
      t->ResetBranchAddresses();return out;
    }""")
    meta=json.loads((work/"input.json").read_text())
    if not restarts:assert 'HOST_REPLAY status 0 events 998' in (work/'replay.log').read_text(errors="ignore")
    combined=Path('/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001/DST_COMBINED/run_00079500_00079600/DST_COMBINED_run3pp_ana581_2026p005_v001-00079516-00000.root')
    def keys(p):
        f=R.TFile.Open(str(p))
        assert f and not f.IsZombie() and not f.TestBit(R.TFile.kRecovered)
        t=f.Get("T")
        entries=list(map(int,R.readJetKeys(t)))
        assert len(entries)==4*t.GetEntries()
        result={}
        for i in range(0,len(entries),4):
            run,ev,bco,gl=entries[i:i+4]
            assert run==79516 and ev not in result
            result[ev]=(i//4,bco,gl)
        f.Close()
        return result
    a=keys(combined)
    b=keys(meta['seed'])
    assert set(a)==set(b) and len(a)==998
    assert all(a[k][1:]==b[k][1:] for k in a)
    vertices={};overlap=0; history=[]
    for j,path in enumerate([work,*restarts]):
        meta_i=json.loads((path/"input.json").read_text())
        assert all(meta_i[k]==meta[k] for k in ("source","sha","release","seed"))
        log=(path/"replay.log").read_text(errors="ignore")
        if j:assert "HOST_REPLAY status 0 events " in log
        with (path/"vertices.csv").open() as f:pv=list(csv.DictReader(f))
        assert len({int(v["event"])for v in pv})==len(pv)
        for v in pv:
            evt=int(v["event"])
            if evt in vertices:
                assert v==vertices[evt],("Repeat disagrees",evt)
                overlap+=1
            vertices[evt]=v
        history.append(dict(directory=str(path),records=len(pv),skip=meta_i.get("skip",0),
                            clean_exit="HOST_REPLAY status 0 events " in log))
    assert set(vertices)<=set(a)
    mask=sum(1<<ii for ii in (12,15,20,21,22,23,32,33,34))
    file=R.TFile.Open(str(folder/'hosts_79516.root'))
    assert file and not file.IsZombie() and not file.TestBit(R.TFile.kRecovered)
    tree=file.Get("hosts")
    assert tree and tree.GetEntries()>0
    source=str(file.Get("source_jet").GetTitle())
    original=R.TFile.Open(source);jt=original.Get("jettree")
    jt.SetBranchStatus("*",0)
    for field in ("run_id","event_id","reco_zvtx","reco_has_zvtx"):
        jt.SetBranchStatus(field,1)
    jt.SetEstimate(10000)
    n=jt.Draw("event_id:reco_zvtx","run_id==79516 && event_id>="+str(min(a))+" && event_id<="+str(max(a)),"goff")
    assert 0<n<10000
    zref={int(jt.GetV1()[i]):float(jt.GetV2()[i]) for i in range(n) if int(jt.GetV1()[i]) in a}
    assert len(zref)==n
    original.Close()
    records={}
    for row in tree:
        ev=int(row.event_id)
        if ev>max(a):break
        if ev not in a: continue
        assert int(row.run_id)==79516 and ev not in records and (a[ev][2]&mask)==int(row.trigger_mask)
        records[ev]=dict(run=79516,segment=0,event=ev,combined_entry=a[ev][0],seed_entry=b[ev][0],
            bco=a[ev][1],gl1_scaled=a[ev][2],jet_tree_entry=int(row.source_entry),bit12=int(row.gl1_bit12),
            jet_index=int(row.jet_index),pt=float(row.jet_pt),gt10=int(row.gt10),eta=float(row.jet_eta),
            phi=float(row.jet_phi),pc_plus_phi=float(row.pc_plus_phi),pc_minus_phi=float(row.pc_minus_phi),
            jet_z=float(row.reco_zvtx))
    file.Close()
    assert records
    rows=[];bad=[]
    for ev,row in records.items():
        v=vertices.get(ev)
        if not v:bad.append([ev,"missing selected PV"]);continue
        x,y,z=map(float,[v["x"],v["y"],v["z"]])
        check=(int(v['run'])==79516 and int(v['bc'])==0 and int(v['ntracks'])>0 and all(map(math.isfinite,[x,y,z]))
               and abs(z)<10 and abs(z-row["jet_z"])<1.e-4)
        if not check:bad.append([ev,"invalid or mismatched PV",z,row["jet_z"]]);continue
        rows.append(dict(**row,pv_key=int(v["svtx_key"]),bc=0,x=x,y=y,z=z,ntracks=int(v['ntracks'])))
    mismatch_jet=[k for k in zref if k not in vertices or abs(float(vertices[k]['z'])-zref[k])>=1.e-4]
    info=dict(input=meta,parts=history,overlap=overlap,jet_entries=len(zref),missing_or_different_z=mismatch_jet,
        pv_extra=len(set(vertices)-set(zref)),combined=str(combined),hosts=str(folder/'hosts_79516.root'),raw_entries=len(a),seed_entries=len(b),
        same_position=sum(a[k][0]==b[k][0] for k in a),pv_rows=len(vertices),hosts5=len(records),verified=len(rows),
        gt10=sum(r['gt10'] for r in rows),bit12=sum(r['bit12'] for r in rows),mismatches=bad,
        max_abs_dz_cm=max((abs(r["jet_z"]-r["z"]) for r in rows),default=None))
    (out/'sync.json').write_text(json.dumps(info,indent=2))
    print('CHECK',json.dumps({k:v for k,v in info.items() if k not in ['input','combined','hosts','parts']})[:620])
    if bad or mismatch_jet: raise ValueError("Vertex mismatch, inspect sync.json")
    with (out/'hosts_79516_00000.csv').open("x") as f:
        wr=csv.DictWriter(f,list(rows[0]))
        wr.writeheader();wr.writerows(sorted(rows,key=lambda d:d["combined_entry"]))
    # Preserve the full ordering for the rolling INTT mask, with no injected vertex on non-host slots.
    rv={r["event"]:r for r in rows}
    with (out/'bc0_slots.txt').open("x") as f:
        for event,(slot,_,_) in a.items():
            r=rv.get(event)
            if r:print(slot,event,r["x"],r["y"],r["z"],r["ntracks"],1,file=f)
            else:print(slot,event,-0.068,0.134,-999,0,0,file=f)
    slots=[v.split() for v in (out/"bc0_slots.txt").read_text().splitlines()]
    assert len(slots)==len(a) and sum(int(r[-1]) for r in slots)==len(rv)
    assert all(int(r[0])==i and a[int(r[1])][0]==i and (int(r[1]) in rv)==bool(int(r[6])) for i,r in enumerate(slots))
if __name__=="__main__":
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    if sys.argv[1]=="--worker":
        scan(*map(Path,sys.argv[2:]))
    else:
        folder,work,*parts=(Path(p).resolve() for p in sys.argv[1:])
        out=Path(tempfile.mkdtemp(prefix='jet_sync_79516_',dir=root/'out'))
        print("Output",out,flush=True)
        cmd='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null || exit 1;exec python3 -B -u "$@"'
        sys.exit(subprocess.call(["bash","--norc","-c",cmd,"read",str(Path(__file__).resolve()),"--worker",str(folder),str(work),str(out),*map(str,parts)],cwd=out))
