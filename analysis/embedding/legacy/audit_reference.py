#!/usr/bin/env python3
"""Validate a completed reference job from the experiment workspace (ana.581)."""
from pathlib import Path
import argparse, csv, json, math, re
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libg4dst")
ROOT.gSystem.Load("libtrack_io")
ROOT.gSystem.Load("libglobalvertex")
ROOT.gInterpreter.Declare("""
#include <ffaobjects/EventHeader.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <globalvertex/SvtxVertexMap.h>
#include <trackbase/TrkrHitSetContainer.h>
std::vector<long long> inspectRef(TTree *t,bool track){
 TObject *oe=nullptr,*ot=nullptr,*ov=nullptr,*oh=nullptr;
 std::vector<long long> result;
 t->SetBranchStatus("*",0);
 auto bind=[&](const char* key, TObject **obj){
   for(auto br:*t->GetListOfBranches()){
    std::string n=br->GetName();if(n.substr(n.rfind("#")+1)!=key)continue;
    t->SetBranchStatus((n+"*").c_str(),1);
    if(t->SetBranchAddress(n.c_str(),obj)<0)return false; return true;
   }
   return false;
 };
 if(track && (!bind("EventHeader",&oe)||!bind("SvtxTrackMap",&ot)||!bind("SvtxVertexMap",&ov)))return {};
 if(!track&&!bind("TRKR_HITSET",&oh))return {};
 for(long long i=0;i<t->GetEntries();i++){
   t->GetEntry(i);
   if(track){
    if(!oe||!ot||!ov)return {};
    auto tr=(SvtxTrackMap*)ot;
    result.push_back(((EventHeader*)oe)->get_EvtSequence());
    result.push_back(tr->size());result.push_back(((SvtxVertexMap*)ov)->size());
   }else{
    if(!oh)return {};
    result.push_back(((TrkrHitSetContainer*)oh)->size());
   }
 }
 t->ResetBranchAddresses();
 return result;
}
""")
def readlines(p):
    return [line.split() for line in p.read_text().splitlines() if line.strip()]
def rootfile(p):
    f=ROOT.TFile.Open(str(p))
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Unreadable or recovered ROOT file '+str(p))
    return f
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("session",type=Path)
    args=ap.parse_args()
    d=args.session.resolve()
    meta=json.loads((d/"run.json").read_text())
    n=meta['settings']['events']; start=meta['settings']['chunk']*n
    paths=list((d/"products").glob("w*"))
    assert len(paths)==1
    product=paths[0];tag=product.name
    def file(prefix,ext="root"):return product/(prefix+"_"+tag+"."+ext)
    log=file("log","txt").read_text()
    report={"run":79516,"tag":tag,"events":n,"commit":meta['commit'],"rc":meta.get('rc'),"wall_s":meta.get('wall_s'),"warnings":[]}
    resume=json.loads((d/'resume.json').read_text()) if (d/'resume.json').exists() else {}
    report['resume']=resume
    complete=(meta.get('rc')==0 and "KFP rc 0" in log) or resume.get('rc')==0
    if not complete:report['warnings'].append("Partial report: KFParticle output not ready.")
    assert "TPC dead pads 21138" in log and "INTT event memory 30" in log
    assert re.search(r"PROD .*poly rc 0 .*jobc rc 0",log) 
    for row in re.findall(r'^.*(?:PASS1|PROD |KFP rc|EMBJOB END|EMBMERGE3 masked sim hits|EMBMERGE2 events \d+).+$',log,re.M):
        print(row)
    details=[]
    root=rootfile(file("pairs")); pairs=root.Get("pairs")
    for i,r in enumerate(pairs):
        assert int(r.isim)==i
        details.append(dict(slot=i,seq=int(r.seq),xing=int(r.xing),mstrobe=int(r.mstrobe)))
    root.Close()
    assert len(details)==n and len({v['seq'] for v in details})==n
    byseq={v['seq']:v for v in details}
    for lane in ("0","x"):
        targets=readlines(file("vtx"+lane,"txt"))[start:start+n]
        truth=readlines(file("side"+lane,"txt"))
        assert len(truth)==len(targets)==n
        f=rootfile(file("sim"+lane));tree=f.Get("T")
        assert tree.GetEntries()==n
        hitsets=list(ROOT.inspectRef(tree,False))
        assert len(hitsets)==n
        f.Close()
        okn=fidn=ngen=0
        for i,(rec,target,vec) in enumerate(zip(details,targets,truth)):
            assert len(vec)==23
            tr=list(map(float,vec))
            ok=int(target[6]); pid=int(tr[1]);m=.497611 if pid==310 else 1.115683
            assert int(target[0])==start+i and int(target[1])==rec['seq'] and int(tr[0])==i and int(tr[2])==ok
            if lane=='x':assert (int(target[5]) if ok else 0)==rec['xing']
            if ok: assert max(abs(float(target[j+2])-tr[j+3]) for j in range(3))<1e-4
            assert abs(math.hypot(tr[9]-tr[3],tr[10]-tr[4])-tr[13])<.0002 and 0<=tr[13]<=4.5001
            assert max(abs(tr[6+j]-tr[16+j]-tr[20+j]) for j in range(3))<.0003
            assert (int(tr[15]),int(tr[19]))=={310:(211,-211),3122:(2212,-211),-3122:(-2212,211)}[pid]
            pt=math.hypot(tr[6],tr[7]);eta=math.asinh(tr[8]/pt);y=math.asinh(tr[8]/math.hypot(m,pt))
            fid=(abs(tr[5])<=10 and .3<=pt<=6 and abs(eta)<=1 and abs(y)<=.5)
            okn+=ok;ngen+=fid;fidn+=int(fid and ok)
            rec['valid_'+lane]=ok;rec['hitsets_'+lane]=hitsets[i];rec['fid_'+lane]=int(fid)
            rec['pt_'+lane]=round(pt,6);rec['lxy_'+lane]=tr[13]
        sp={310:'K_S0',3122:'Lambda0',-3122:'Lambda0bar'}[pid]
        if not complete:
            report[lane]=dict(pid=pid,entries=n,targets=okn,nonempty_sim=sum(v>0 for v in hitsets),den=ngen,den_vtx=fidn)
            continue
        f=rootfile(file("eff"+lane))
        counts={prefix+suffix:int(f.Get(prefix+'_'+sp+'_vspT'+suffix).GetEntries()) for prefix in ('den','num','numw') for suffix in ('','_vtx')}
        assert (ngen,fidn)==(counts['den'],counts['den_vtx'])
        f.Close()
        report[lane]=dict(pid=pid,entries=n,targets=okn,nonempty_sim=sum(v>0 for v in hitsets),**counts)
    f=rootfile(file('emb')); t=f.Get('T')
    cols=list(ROOT.inspectRef(t,True))
    assert len(cols)==3*t.GetEntries() and len(cols)>0
    seen=set()
    for seq,tracks,vertices in zip(cols[0::3],cols[1::3],cols[2::3]):
        assert seq in byseq and seq not in seen
        seen.add(seq)
        byseq[seq].update(tracks=tracks,vertices=vertices)
    f.Close()
    report.update(emb_entries=len(seen),missing_reco=sorted(set(byseq)-seen),tracks=sum(cols[1::3]),vertices=sum(cols[2::3]))
    for c in (['pipi','ppi'] if complete else []):
        p=file("kfp_"+c)
        for row in details:row[c]=0
        if not p.exists():
            report['warnings'].append('No '+c+' file, inspect the KFParticle log for an empty channel')
            continue
        k=rootfile(p);tree=k.Get("DecayTree")
        report[c]=int(tree.GetEntries())
        tree.SetBranchStatus('*',0);tree.SetBranchStatus('eventNumber',1)
        for row in tree:
            seq=int(row.eventNumber)
            assert seq in seen, (seq,c)
            byseq[seq][c]+=1
        k.Close()
    with (d/('events.csv' if complete else 'pre_events.csv')).open('w') as f:
        out=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in details for k in row)))
        out.writeheader();out.writerows(details)
    (d/('audit.json' if complete else 'pre_audit.json')).write_text(json.dumps(report,indent=2))
    print(json.dumps(report))
if __name__=='__main__':main()
