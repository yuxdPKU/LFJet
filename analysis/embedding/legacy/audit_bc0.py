#!/usr/bin/env python3
"""Validate the BC0 injection stream and compare to a strict reconstructed BC0 pair."""
from pathlib import Path
import os, re, sys, tempfile, math, csv, json, collections, resource, subprocess
from run_reference import HERE, REF, PREFIX, UPSTREAM, git_bytes
from replay_reference import parent

SPECIES = {310:"K_S0",3122:"Lambda0",-3122:"Lambda0bar"}

def instrument(out):
    """Keep the pinned cuts and match logic. Record truth-bin passes and add an independent BC0 counter."""
    c=git_bytes("show",REF+":TrkEmbedding/emb/v2l/code/effemb3t.C").decode()
    def edit(before, after):
        nonlocal c
        if c.count(before)!=1:raise ValueError("Incompatible macro: "+before)
        c=c.replace(before,after)
    edit(PREFIX,str(UPSTREAM/"TrkEmbedding"))
    edit('void effemb3t(','''std::map<int,double> bcpt;
std::set<int> bcvalid, bcany, bcstrict, bcpos, bctwo;
std::map<int,int> bcslots;
void effemb3t(''')
    edit('TFile* fo = new TFile(outf, "RECREATE");','''bcpt.clear();bcvalid.clear();bcany.clear();bcstrict.clear();bcpos.clear();bctwo.clear();bcslots.clear();
  TMemFile* fo = new TMemFile(outf,"RECREATE");''')
    edit('pmap[sq] = is; } }','''pmap[sq] = is; } if ((long)pmap.size()!=P->GetEntries()) throw std::runtime_error("duplicate data event");
    bcslots=pmap; delete pf; }''')
    edit('vt.push_back(t);','''if(bcpt.count(seq)) throw std::runtime_error("multiple probes");
    bcpt[seq]=t.pt; if(vok.count(seq)) bcvalid.insert(seq); vt.push_back(t);''')
    edit('auto F = [&]', 'std::vector<TTreeFormula*> forms; auto F = [&]')
    edit('e.c_str(), K); return f;', 'e.c_str(), K); if(!f->GetNdim()) throw std::runtime_error(e); forms.push_back(f); return f;')
    edit('std::set<std::pair<int, int>> used;', '''auto bc1=F("track_1_bunch_crossing"),bc2=F("track_2_bunch_crossing");
    std::set<std::pair<int, int>> used;''')
    edit('if (t.sp != s || used.count({seq, (int) j})) continue;', 'if (t.sp != s) continue;')
    edit('if (!(m[0] && m[1])) continue;', '''if (!(m[0] && m[1])) continue;
          if(bc1->EvalInstance()==0 && bc2->EvalInstance()==0) bcstrict.insert(seq);
          if(used.count({seq, (int) j})){bctwo.insert(seq); continue;}
          bcany.insert(seq); if(fcutw[s]->EvalInstance()!=0)bcpos.insert(seq);''')
    edit('} }\n  for (int s = 0; s < 3; s++) printf("EFFEMB ','''}
    for (auto *item:forms)delete item;
    delete kf; }
  for (int s = 0; s < 3; s++) printf("EFFEMB ''')
    edit('fo->Write(); fo->Close(); }','''for(int seq:kseq)if(!bcslots.count(seq))throw std::runtime_error("unpaired reco event");
  delete fo; }''')
    (out/"effemb3t_bc0.C").write_text('#include <TMemFile.h>\n'+c)

def select(mode):
    if mode=="smoke":
        return ["wK79516_s00000_c0","wL79516_s00000_c1","wA79516_s00000_c2"]
    if mode=="archive":
        names=sorted(p.name for p in (parent/"v2lm_79516").iterdir() if re.fullmatch("w[KLA]79516_s[0-9]{5}_c[012]",p.name) and "_s00000_" not in p.name)
        # Select evenly spaced segments common to all three species, before looking at outcomes.
        sets=collections.defaultdict(list)
        for name in names:sets[name.split("_")[1]].append(name)
        usable=sorted(s for s,items in sets.items() if len(items)==3 and set(u[1] for u in items)==set("KLA") and set(u[-1] for u in items)==set("012"))
        assert len(usable)>=160
        return [u for i in range(160) for u in sets[usable[(2*i+1)*len(usable)//320]]]
    d=(HERE/"out"/mode).resolve()
    assert d.parent==(HERE/"out").resolve() and d.name.startswith("bc0_run79516_")
    plan=json.loads((d/'plan.json').read_text())
    names=[]
    for i,(j,k) in enumerate(plan):
        text=(d/f"task_{i}.out").read_text()
        assert "Worker status 0 wall seconds" in text
        path=Path(next(line.split()[1] for line in text.splitlines() if line.startswith("Session "))).resolve()
        assert path.parent==d.parent
        meta=json.loads((path/'run.json').read_text())
        assert meta['rc']==0 and meta['commit']==REF and meta['mask_pads']==21138
        assert meta["settings"]==dict(segment=j,chunk=k,events=64)
        names.append(str(path))
    return names

def worker(out):
    import ROOT as R
    R.gROOT.SetBatch(True)
    assert R.gSystem.Load("libg4dst")>=0
    R.gInterpreter.ProcessLine(".L "+str(out/'effemb3t_bc0.C'))
    tasks=json.loads((out/'inputs.json').read_text())
    with (out/'blocks.jsonl').open('w') as record,(out/'truth.csv').open('w') as h:
        wr=csv.writer(h)
        wr.writerow(["tag","species","event","slot","truth_pt","ref","both_bc0"])
        for it,item in enumerate(tasks):
            archival=item.startswith("w")
            if archival:
                tag=item
                truth=parent/"v2l_79516"/tag
                rec=parent/"v2lm_79516"/tag
            else:
                rec,=list((Path(item)/'products').glob('w*'))
                tag=rec.name
                truth=rec
            def f(s):return str(rec/(s+"_"+tag+".root"))
            def txt(s):return truth/(s+"_"+tag+".txt")
            k="kfpu" if archival else "kfp"
            saved=f("eff3t0u" if archival else "eff0")
            print("INPUT",tag,flush=True)
            with (rec/("log_"+tag+".txt")).open(errors="replace") as log:
                mask=next(line for line in log if 'TPC dead pads' in line)
            assert "INTT event memory 30" in mask and ("16412" if archival else "21138") in mask,mask
            args=[f(k+"_pipi"),f(k+"_ppi"),str(txt("side0")),f("pairs"),str(txt("vtx0"))]
            for p in args[:2]+[saved,args[3]]:
                g=R.TFile.Open(p)
                assert g and not g.IsZombie() and not g.TestBit(R.TFile.kRecovered)
                if p in args[:2]:assert g.Get("DecayTree")
                g.Close()
            R.effemb3t(*args,"counters.root")
            slots={int(v.first):int(v.second) for v in R.bcslots}
            den={int(v.first):float(v.second) for v in R.bcpt}
            valid,ref,both,positive,multi=[set(map(int,v)) for v in (R.bcvalid,R.bcany,R.bcstrict,R.bcpos,R.bctwo)]
            assert both<=ref<=set(den) and valid<=set(den)
            vs={int(a[1]):a for a in (s.split() for s in txt("vtx0").read_text().splitlines())}
            ss=[list(map(float,r.split())) for r in txt("side0").read_text().splitlines()]
            pid=int(ss[0][1]); name=SPECIES[pid]
            assert len(slots)==len(set(slots.values())) and sorted(slots.values())==list(range(len(slots)))
            assert len(slots)==64 if not archival else 0<len(slots)<=200
            targets=0
            for seq,i in slots.items():
                a=ss[i]; v=vs[seq]; ok=int(v[6]); targets+=ok
                assert len(a)==23 and int(a[1])==pid and int(v[0])==i+int(tag[-1])*(200 if archival else 64)
                assert int(a[0])==i and int(a[2])==ok
                if ok:assert max(abs(a[3+j]-float(v[j+2])) for j in range(3))<1e-4
                pt=math.hypot(a[6],a[7])
                m=.497611 if pid==310 else 1.115683
                fid=abs(a[5])<=10 and .3<=pt<=6 and abs(math.asinh(a[8]/pt))<=1 and abs(math.asinh(a[8]/math.hypot(m,pt)))<=.5
                assert fid==(seq in den) and bool(fid and ok)==(seq in valid)
                if seq in valid:wr.writerow([tag,name,seq,i,pt,int(seq in ref),int(seq in both)])
            g=R.TFile.Open(saved)
            expected=[int(g.Get(prefix+"_"+name+"_vspT"+suffix).GetEntries()) for prefix in ["den","num","numw"] for suffix in ("","_vtx")]
            g.Close()
            observed=[len(den),len(valid),len(ref),len(ref&valid),len(positive),len(positive&valid)]
            assert observed==expected,(tag,observed,expected)
            row=dict(tag=tag,species=name,slots=len(slots),targets=targets,fid=len(den),valid=len(valid),all_match=len(ref),matched=len(ref&valid),strict=len(both&valid),positive=len(positive&valid),multi=len(multi&valid))
            print(json.dumps(row),file=record,flush=True)
            if it%15==0:print("OK",it+1,flush=True)
    summarize(out)

def summarize(out):
    rows=[json.loads(x) for x in (out/"blocks.jsonl").read_text().splitlines()]
    assert len(rows)==len(json.loads((out/"inputs.json").read_text()))==len({d['tag'] for d in rows})
    results={}
    for name in SPECIES.values():
        items=[r for r in rows if r['species']==name]
        totals={k:sum(x[k] for x in items) for k in rows[0] if k not in ("tag","species")}
        totals["blocks"]=len(items)
        n=totals["valid"]
        if n:
            p=totals["strict"]/n
            totals["eff"]=p
            totals["wilson_1sigma"]=[(p+.5/n+sign*math.sqrt(p*(1-p)/n+.25/(n*n)))/(1+1/n) for sign in [-1,1]]
            if len(items)>1:
                totals["block_se"]=math.sqrt(len(items)/(len(items)-1)*sum((r["strict"]-p*r["valid"])**2 for r in items))/n
        results[name]=totals
        print("RESULT",name,json.dumps(totals))
    (out/'summary.json').write_text(json.dumps(results,indent=2))

def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    os.umask(0o077)
    if len(sys.argv)==3 and sys.argv[1]=="--worker":
        worker(Path(sys.argv[2]))
        return
    assert len(sys.argv)==2 and git_bytes("rev-parse","HEAD").decode().strip()==REF
    assert not git_bytes("status","--porcelain","--","TrkEmbedding/config","TrkEmbedding/util")
    tasks=select(sys.argv[1])
    out=Path(tempfile.mkdtemp(prefix="bc0_counts_",dir=HERE/"out"))
    print("Counts",out,len(tasks),flush=True)
    instrument(out)
    (out/'inputs.json').write_text(json.dumps(tasks,indent=2))
    command='source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 1; exec python3 -B -u "$@"'
    env={k:v for k,v in os.environ.items() if not k.startswith("EFF")}
    with (out/'stdout.log').open('w') as log:
        p=subprocess.run(["bash","--norc","-c",command,"run",str(Path(__file__).resolve()),"--worker",str(out)],cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT)
    lines=(out/"stdout.log").read_text(errors="replace")
    print(lines[-1700:])
    if p.returncode:sys.exit(p.returncode)
    assert (out/"summary.json").is_file()

if __name__=="__main__":main()
