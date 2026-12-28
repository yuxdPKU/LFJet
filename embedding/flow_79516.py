#!/usr/bin/env python3
"""Cumulative Kshort diagnostics for both injection streams, with a common daughter-ID requirement."""
import argparse, collections, csv, sys, math, json, re, itertools, os, resource, subprocess, tempfile
from pathlib import Path
from run_reference import REF, UPSTREAM, HERE, git_bytes

def calculate(out):
    import ROOT as R
    R.gROOT.SetBatch(True)
    for lib in ("libg4dst","libtrack_io"):R.gSystem.Load(lib)
    macro=git_bytes("show",REF+":TrkEmbedding/emb/v2l/code/effemb3t.C").decode()
    pt=next(l for l in macro.splitlines() if l.startswith("static const HistogramInfo PTW"))
    spec=next(l for l in macro.splitlines() if "const std::vector<HistogramInfo> vars4" in l)
    xc=re.search(r'const std::string xc = ("[^"]*")',macro)[1]
    code="""
#include <ffaobjects/EventHeader.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include "CUTS_HEADER"
PT_DECL
std::string referenceCut() {
  VAR_DECL
  std::string c=generate_selection_cutstring(StandardCuts::data_K_S0_cuts,vars4);
  std::string cross=CROSSING;
  auto p=c.find(cross);
  if(p!=std::string::npos)c.erase(p,cross.size());
  return c;
}
std::vector<double> trackInfo(TTree* t) {
  std::vector<double> out;
  TObject *header=nullptr, *map=nullptr;
  t->SetBranchStatus("*",0);
  t->SetBranchStatus("DST#EventHeader*",1);t->SetBranchStatus("DST#SVTX#SvtxTrackMap*",1);
  t->SetBranchAddress("DST#EventHeader",&header);
  t->SetBranchAddress("DST#SVTX#SvtxTrackMap",&map);
  for(long long i=0;i<t->GetEntries();++i){
    t->GetEntry(i);
    if(!map||!header)throw std::runtime_error("Missing DST node");
    int seq=((EventHeader*)header)->get_EvtSequence();
    for(auto &[id,q]:*(SvtxTrackMap*)map)if(q){
      out.push_back(seq);out.push_back(id);out.push_back(q->get_charge());out.push_back(q->get_pt());
      out.push_back(q->get_eta());out.push_back(q->get_phi());out.push_back(q->get_crossing());
    }
  }
  t->ResetBranchAddresses();return out;
}
""".replace("CUTS_HEADER",str(UPSTREAM/"TrkEmbedding/config/cuts.h")).replace("PT_DECL",pt).replace("VAR_DECL",spec).replace("CROSSING",xc)
    assert R.gInterpreter.Declare(code)
    cuts=str(R.referenceCut())
    (out/"cuts.txt").write_text(cuts)
    def good(obs,truth):
        q,pt,eta,phi,bc=obs
        pid,x,y,z=truth
        p=math.hypot(x,y)
        return q*pid>0 and abs(eta-math.asinh(z/p))<.03 and abs(math.remainder(phi-math.atan2(y,x),2*math.pi))<.03 and abs(pt/p-1)<.15
    results=[]
    for dirname in json.loads((out/"inputs.json").read_text()):
        d=Path(dirname)
        product,=list((d/"products").glob("wKshort*"))
        tag=product.name
        meta=json.loads((d/"run.json").read_text())
        assert meta["commit"]==REF and meta["mask_pads"]==21138 and meta["rc"]==0
        n=meta["settings"]["events"]
        def file(prefix,ext="root"):return product/(prefix+"_"+tag+"."+ext)
        def read(prefix):
            g=R.TFile.Open(str(file(prefix)))
            assert g and not g.IsZombie() and not g.TestBit(R.TFile.kRecovered)
            return g
        g=read("pairs")
        sim={int(i.seq):(int(i.isim),int(i.xing)) for i in g.Get("pairs")}
        assert len(sim)==n and sorted(i for i,x in sim.values())==list(range(n))
        g.Close()
        g=read("emb")
        tr=list(R.trackInfo(g.Get("T")))
        assert len(tr)%7==0 and len(tr)>0
        tracks=collections.defaultdict(dict)
        for i in range(0,len(tr),7):
            seq,tid=map(int,tr[i:i+2])
            assert seq in sim and tid not in tracks[seq]
            tracks[seq][tid]=tr[i+2:i+7]
        g.Close()
        g=read("kfp_pipi")
        tree=g.Get("DecayTree")
        cut=R.TTreeFormula("active",cuts,tree)
        assert cut.GetNdim()>0
        cands=collections.defaultdict(list)
        for ev in tree:
            seq=int(ev.eventNumber)
            def vals(i):
                def get(a):return tree.GetBranch("track_"+str(i)+"_"+a).GetListOfLeaves().At(0).GetValue()
                return int(get("track_ID")), [get(a) for a in ("charge","pT","pseudorapidity","phi","bunch_crossing")]
            u,v=vals(1),vals(2)
            ids=tuple(sorted([u[0],v[0]]))
            assert ids[0]!=ids[1] and all(j in tracks[seq] for j in ids)
            cands[seq].append((ids,u[1],v[1],bool(cut.EvalInstance())))
        del cut
        g.Close()
        for lane in ["0","x"]:
            side=[list(map(float,row.split())) for row in file("side"+lane,"txt").read_text().splitlines()]
            vx={int(r[1]):r for r in [line.split() for line in file("vtx"+lane,"txt").read_text().splitlines()]}
            assert len(side)==n
            tally=collections.Counter()
            for seq,(i,x) in sim.items():
                tally["hosts"]+=1
                b=0 if lane=="0" else x
                a=side[i];v=vx[seq]
                assert int(a[1])==310 and int(a[0])==i and int(v[6])==int(a[2]) and int(v[0])==meta["settings"]["chunk"]*n+i
                if not int(v[6]):continue
                if lane=="x":assert int(v[5])==x and 0<x<360
                assert max(abs(float(v[k+2])-a[k+3]) for k in range(3))<.0001
                tally["valid"]+=1
                pt=math.hypot(a[6],a[7])
                if abs(a[5])>10 or pt<.3 or pt>6 or abs(math.asinh(a[8]/pt))>1 or abs(math.asinh(a[8]/math.hypot(.497611,pt)))>.5:continue
                tally["fid"]+=1
                pos,neg=a[15:19],a[19:23]
                assert pos[0]==211 and neg[0]==-211
                legs=[[k for k,z in tracks[seq].items() if z[-1]==b and good(z,h)] for h in (pos,neg)]
                pairs={tuple(sorted((u,v))) for u,v in itertools.product(*legs) if u!=v}
                tally["tracks"]+=int(bool(pairs))
                ref=selected=matched=kfp=False
                for ids,u,v,ok in cands[seq]:
                    if ids in pairs:kfp=True
                    if not ((good(u,pos) and good(v,neg)) or (good(u,neg) and good(v,pos))):continue
                    if ok:
                        ref=True
                        if ids not in pairs or u[-1]!=b or v[-1]!=b:
                            def dif(z):
                                q,lt,et,ph,bc=z
                                _,px,py,pz=pos if q>0 else neg
                                p=math.hypot(px,py)
                                return [int(bc),round(lt/p-1,6),round(et-math.asinh(pz/p),6),round(math.remainder(ph-math.atan2(py,px),2*math.pi),6)]
                            print("TRACE",tag,lane,seq,b,ids,"Svtx",[dif(tracks[seq][a1]) for a1 in ids],"KFP",[dif(z) for z in sorted([u,v],key=lambda z:z[0])],flush=True)
                    if ids in pairs and u[-1]==b and v[-1]==b:
                        matched=True
                        if ok:selected=True
                for key,flag in zip(["ref","kfp","matched","selected"],[ref,kfp,matched,selected]):tally[key]+=int(flag)
            f=read("eff"+lane)
            for var,key in (("den","fid"),("num","ref")):
                assert int(f.Get(var+"_K_S0_vspT_vtx").GetEntries())==tally[key],(tag,lane,var,tally)
            f.Close()
            results.append(dict(tag=tag,lane=lane,**tally))
        print("OK",tag,flush=True)
    (out/"counts.json").write_text(json.dumps(results,indent=2))
    for k in ("0","x"):
        rows=[r for r in results if r["lane"]==k]
        totals={v:sum(row.get(v,0) for row in rows) for v in ("hosts","valid","fid","tracks","kfp","matched","selected","ref")}
        print("TOTAL",k,len(rows),json.dumps(totals))

def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    if sys.argv[1]=="--read":
        calculate(Path(sys.argv[2]))
        return
    assert git_bytes("rev-parse","HEAD").decode().strip()==REF and not git_bytes("status","--porcelain","--","TrkEmbedding/config","TrkEmbedding/util")
    d=(HERE/"out"/sys.argv[1]).resolve()
    assert d.parent==(HERE/"out").resolve() and d.name.startswith("bc0_run79516_")
    names=[]
    for i,(seg,k) in enumerate(json.loads((d/"plan.json").read_text())):
        if (seg+k)%3:continue
        file=d/f"task_{i}.out"
        if not file.exists():continue
        lines=file.read_text().splitlines()
        if not any("Worker status 0 wall seconds" in a for a in lines):continue
        path=Path(next(row.split()[1] for row in lines if row.startswith("Session "))).resolve()
        assert path.parent==d.parent and path.name.startswith(f"run79516_s{seg:05d}_c{k}_n64_")
        names.append(str(path))
    assert names and len(set(names))==len(names)
    out=Path(tempfile.mkdtemp(dir=d,prefix="ks_flow_"))
    print("Output",out,len(names),flush=True)
    (out/"inputs.json").write_text(json.dumps(names))
    command='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 >/dev/null || exit 1;exec python3 -B -u "$@"'
    with (out/'flow.log').open('w') as log:
        p=subprocess.run(["bash","--norc","-c",command,"read",str(Path(__file__).resolve()),"--read",str(out)],cwd=out,env={k:v for k,v in os.environ.items() if not k.startswith("EFF")},stdout=log,stderr=subprocess.STDOUT)
    lines=(out/"flow.log").read_text(errors="replace")
    print('\n'.join(x for x in lines.splitlines() if x.startswith(('TRACE','TOTAL'))) if not p.returncode else lines[-900:])
    sys.exit(p.returncode)

if __name__=="__main__":main()
