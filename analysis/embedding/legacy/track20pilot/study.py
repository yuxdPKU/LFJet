#!/usr/bin/env python3
"""Run 79529, 2,000 hosts. Route B with entry 0 retained."""
from pathlib import Path as P
import os,sys,json,re,csv,hashlib,shutil,time,subprocess
from launch import launch
base=P(__file__).resolve().parent; w=base.parent
root=P((base/'run_path.txt').read_text().strip())
cases=root/'manifest.csv'
ref=w/'out/acts_sv_4c75x_ec/KS_JC/acts'
cfg=json.loads((root/'common/sync.json').read_text())

run=79529
def raw(s):return cfg['combined'].replace('-00000.root',f'-{s:05d}.root')
def once(s,key,val):
    assert s.count(key)==1,key
    return s.replace(key,val)
def read(p):
    with p.open()as f:return list(csv.DictReader(f))
def head(mode,n):
    s=(ref/'JetMerge.h').read_text().replace('79516','79529').replace('21138','25107')
    s=once(s,'targets.size()!=18||m_x0.size()!=18',f'targets.size()!={n}||m_x0.size()!={n}')
    s=once(s,'hits->GetEntries()!=18',f'hits->GetEntries()!={n}')
    s=once(s,'TFile::Open("../sim.root"','TFile::Open("sim.root"')
    s=once(s,'m_n-1<<","<<m_isim','targets.at(m_seq).entry<<","<<m_isim')
    s=once(s,'!gl||gl->getBCO()', '!gl||gl->getBCO()')
    if mode in ['B','C']:
        s=once(s,'||target->second.entry!=m_n-1||','||')
        s=once(s,'if(target==targets.end())return Fun4AllReturnCodes::ABORTEVENT;',r"""
    if(target==targets.end())return (m_n==1 && allowFirst)?Fun4AllReturnCodes::ABORTEVENT:bad;
    std::ifstream mf("masks.dat");
    int seq,entry,num,segment,run;
    unsigned long long bco;
    bool found=false;
    while(mf>>run>>segment>>entry>>seq>>bco>>num){
      std::set<uint32_t> dead;
      for(int idx=0;idx<num;++idx){uint32_t k; if(!(mf>>k))return bad; dead.insert(k);}
      if(seq==m_seq){
        if(found||int(dead.size())!=num||bco!=target->second.bco||entry!=target->second.entry||
           run!=79529||segment!=std::stoi(getenv("LFSEG")))return bad;
        found=true;
        m_inttdead=std::move(dead);
      }
    }
    if(!found)return bad;
""")
    s=s.replace('  int process_event(PHCompositeNode* top) override {',r"""
  std::ofstream fp{"hit_keys.csv"};
  void snapshot(const char* which,TrkrHitSetContainer* dh){
    unsigned long long count[4]={},sum[4]={},h[4]={},h2[4]={};
    for(auto r=dh->getHitSets();r.first!=r.second;++r.first){
      auto k=r.first->first;auto id=TrkrDefs::getTrkrId(k);
      int j=id==TrkrDefs::mvtxId?0:id==TrkrDefs::inttId?1:id==TrkrDefs::tpcId?2:3;
      for(auto u=r.first->second->getHits();u.first!=u.second;++u.first){
        auto *v=u.first->second;
        unsigned long long x=(static_cast<unsigned long long>(k)<<32)|u.first->first;
        x^=(v->getAdc()+1ULL)*0x9e3779b97f4a7c15ULL;
        x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;x^=x>>31;
        ++count[j];sum[j]+=v->getAdc();h[j]^=x;h2[j]+=x;
      }
    }
    for(int j=0;j<4;++j)fp<<m_seq<<","<<which<<","<<j<<","<<count[j]<<","<<sum[j]<<","<<h[j]<<","<<h2[j]<<"\n";
    fp.flush();
  }
  int process_event(PHCompositeNode* top) override {""",1)
    s=once(s,'    int add[4]={0}', '    snapshot("before",dh);\n    int add[4]={0}')
    s=once(s,'    m_c=m_ms=0;', '    snapshot("after",dh);\n    m_c=m_ms=0;')
    if mode=='prep':
        s=once(s,'if(target==targets.end())return Fun4AllReturnCodes::ABORTEVENT;', 'if(target==targets.end())return m_n==1?Fun4AllReturnCodes::EVENT_OK:Fun4AllReturnCodes::ABORTEVENT;')
    return s
pack=r"""
    auto *rawOut=new Fun4AllDstOutputManager("BGRAW","raw.root");
    for(auto *dst:{rawOut}){
      for(const char* key:{"Sync","EventHeader","GL1RAWHIT","14001","MbdRawContainer","TOWERS_CEMC","TOWERS_HCALIN","TOWERS_HCALOUT"})dst->AddNode(key);
    }
    {TDirectory::TContext scope;
     TFile file(seedInput.c_str(),"READ");
     auto *tree=file.Get<TTree>("T");if(!tree)gSystem->Exit(15);
     for(auto* branch:*tree->GetListOfBranches()){
       std::string name=branch->GetName();rawOut->AddNode(name.substr(name.rfind('#')+1));
     }}
    se->registerOutputManager(rawOut);

    const int rcPack=se->run(nEvents);
    se->End();delete se;
    std::cout<<"PACK status "<<rcPack<<std::endl;
    gSystem->Exit(rcPack==0?0:1);
}
"""
def macro(mode):
    src=(ref/'Fun4All_LF_jet_seed.C').read_text().replace('newcdbtag','2026p007')
    src=once(src,'register_lfjet_vertex(vertexQAFile);','Global_Reco(); register_lfjet_vertex(false);')
    if mode=='prep':
        src=src[:src.index('    if (DoClustering)')]+pack
        src=src.replace('#include "JetSVCheck.h"','')
    if mode in ('B','C'):
        src=once(src,'    if (use_calofitting)\n','    if (false)\n')
    if mode=='C':
        i=src.index('    if (DoUnpacking)')
        j=src.index('    if (DoClustering)',i)
        src=src[:i]+'    se->registerSubsystem(new JetGate(mergeBC0));\n    se->registerSubsystem(mergeBC0);\n'+src[j:]
    if mode=='prep':return src
    src=once(src,'    const int runStatus = se->run(nEvents);','    const int runStatus = se->run(nEvents);\n    std::cout<<"IO20 bytes "<<TFile::GetFileBytesRead()<<" calls "<<TFile::GetFileReadCalls()<<std::endl;')
    return src
def finish(p):
    hosts=json.loads((p/'hosts.json').read_text())
    rows=read(p/'merge.csv')
    assert len(rows)==len(hosts)>0
    assert all((p/file).stat().st_size>0 for file in ['raw.root'])
    with (p/'masks.dat').open('w') as f:
        for r,h in zip(rows,hosts):
            assert r['seq']==h['event'] and r['entry']==h['raw_entry'] and r['bco']==h['bco']
            ks=[int(i)for i in r['mask_keys'].split('|') if i]
            assert len(ks)==len(set(ks))==int(r['intt_dead'])
            print(run,h['segment'],h['raw_entry'],h['event'],h['bco'],len(ks),*ks,file=f)
def physics(folder,sp,hosts,lookup):
    n=len(hosts)
    (folder/'JetSVCheck.h').write_text(once((ref/'JetSVCheck.h').read_text(),'target.size()!=18',f'target.size()!={n}'))
    b=root/('b%02d'%int(hosts[0]['batch']))
    tx=json.loads((b/'tasks.json').read_text())
    if sp!='DATA':
        (folder/'sim.root').symlink_to(b/sp/'sim.root')
    tab=read(b/'common/selected.csv')
    with (folder/'sv.dat').open("w")as f:
        for k in (tx if sp=='DATA' else [sp]):
            truth=(b/k/'truth.txt').read_text().splitlines()
            assert len(truth)==len(tab) and (b/k/'simulate.ok').exists()
            for h in hosts:
                i=lookup[h['event']]
                row=truth[i].split()
                assert int(row[0])==i and tab[i]['event']==h['event'] and row[2]=='1'
                print(k,i,h['event'],*row[9:12],file=f)
def job(p,mode,sp,stage,lookup):
    seg=int(p.name[1:])
    key=mode+'_'+p.name+'_'+sp
    if stage.startswith('smoke'):key=stage+'_'+key
    hosts=json.loads((p/'hosts.json').read_text())
    n=len(hosts)
    folder=root/key
    assert not (folder/(stage+".sh")).exists()
    folder.mkdir(exist_ok=True)
    x=raw(seg)
    if mode in ('B','C'):
        prep=root/('prep_'+p.name+'_DATA')
        x=str(folder/P(x).name)
        P(x).symlink_to(prep/('raw.root' if mode=='B'else 'hits.root'))
        (folder/'masks.dat').symlink_to(prep/'masks.dat')
    shutil.copyfile(p/'hosts.json',folder/'hosts.json')
    (folder/'Fun4All_LF_jet_seed.C').write_text(macro(mode))
    extra=int(all(int(r['raw_entry'])!=0 for r in hosts))
    hdr=head(mode,n).replace('&& allowFirst','&& '+str(extra))
    if mode=='prep' and extra:
        hdr=once(hdr,'    snapshot("before",dh);','    if(m_n==1)return Fun4AllReturnCodes::EVENT_OK;\n    snapshot("before",dh);')
    (folder/'JetMerge.h').write_text(hdr)
    shutil.copyfile(root/'KFParticle_selections.C',folder/'KFParticle_selections.C')
    with (folder/'hosts.dat').open("w") as f,(folder/'slots.txt').open("w")as g:
        for j,h in enumerate(hosts):
            idx=lookup[h['event']]
            print(idx,h['raw_entry'],h['event'],h['bco'],file=f)
            print(h['raw_entry'],h['event'],0,0,h['jet_z'],0,1,file=g)
    if stage.startswith('smoke'):
        macrofile=folder/'Fun4All_LF_jet_seed.C'
        macrofile.write_text(macrofile.read_text().replace('#include "JetSVCheck.h"','').replace('se->registerSubsystem(new JetSVCheck());',''))
    elif mode!='prep':physics(folder,sp,hosts,lookup)
    start=(ref.parent/'acts.sh').read_text().split('cd "acts"')[0].replace('new.13','ana.591')
    events=n+extra if mode in ('B','C') else int((p/"entries.txt").read_text())
    script=start+f"""
export LD_LIBRARY_PATH="{root}/frozen/lib:$LD_LIBRARY_PATH"
export ROOT_INCLUDE_PATH="{root}/frozen/include:$ROOT_INCLUDE_PATH"
test -s "{root}/frozen/include/lfjet/LFJetVertexSelection.h"
test -s "{root}/frozen/lib/libLFJetVertexSelection.so"
export LFSEG={seg}
[[ "$OFFLINE_MAIN" == */ana.591 ]]
unset LFJET_BASELINE EMBXINGFILE
{'export LFJET_BASELINE=1' if sp=='DATA' else 'test -s sim.root'}
export EMBTPCDEAD="{root}/common/tpcdead_79529.txt" EMBTPCSHIFT=8 EMBSYS=pp EMBINTTMEM=30 EMBTPCPED=74.4
export EMBX0FILE="$PWD/slots.txt"
/usr/bin/time -v -o timing.txt root.exe -l -b -q 'Fun4All_LF_jet_seed.C({events},"{x}","./",false,true,0,false,"pv.root")' >reco.log 2>&1
grep -q 'TPC dead pads 25107' reco.log
test "$(wc -l < merge.csv)" -eq {n+1}
"""
    if mode=='prep':script+=f"""grep -q 'PACK status 0' reco.log
/usr/bin/python3 -B {base}/study.py finish
"""
    else:script+="""grep -q 'Finished' reco.log
"""
    if not stage.startswith('smoke') and mode!='prep':script+='test -s acts.csv\n'
    (folder/(stage+'.sh')).write_text(script+f"touch {stage}.ok\n")
    return key
if __name__=='__main__':
    os.umask(0o077)
    if sys.argv[1]=='finish':finish(P.cwd())
    elif sys.argv[1]=='prep':
        table=read(cases)
        lookup={x['event']:int(x['slot']) for x in table}
        dirs=sorted(set('s%05d'%int(x['segment']) for x in table))
        assert len(dirs)==6 and len(lookup)==268
        jobs=[job(root/s,'prep','DATA','pack',lookup)for s in dirs]
        launch(root,'pack',jobs)
