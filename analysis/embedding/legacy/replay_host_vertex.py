#!/usr/bin/env python3
"""Replay the data vertex selection on the first 79516 seed DST, without KFParticle."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,shutil,tempfile,resource,csv
here=Path(__file__).resolve().parent
lf=here.parents[2]
version='run3pp_ana591_preliminary_20261221'
batch=lf/'log/lfseed591_20261218'
macros=lf/'macro'
dump=r"""
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <ffaobjects/EventHeader.h>
#include <phool/getClass.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fstream>
#include <iomanip>
class HostVertexDump : public SubsysReco {
  std::ofstream out;
public:
  HostVertexDump():SubsysReco("HostVertexDump"),out("vertices.csv"){
    out<<"run,event,svtx_key,bc,x,y,z,ntracks\n"<<std::setprecision(12);
  }
  int process_event(PHCompositeNode *node) override {
    auto *h=findNode::getClass<EventHeader>(node,"EventHeader");
    auto *g=findNode::getClass<GlobalVertexMap>(node,"GlobalVertexMap");
    auto *m=findNode::getClass<SvtxVertexMap>(node,"SvtxVertexMap");
    if(!g||!h||!m||g->empty()||!out)return Fun4AllReturnCodes::ABORTRUN;
    auto *v=g->begin()->second;
    if(!v)return Fun4AllReturnCodes::ABORTRUN;
    const auto it=v->find_vertexes(GlobalVertex::SVTX);
    if(it==v->end_vertexes()||it->second.size()!=1||!it->second.front())return Fun4AllReturnCodes::ABORTRUN;
    auto id=it->second.front()->get_id();
    const auto *sv=m->get(id);
    if(!sv||sv->get_beam_crossing()!=0||std::abs(sv->get_z()-v->get_z())>1e-5)return Fun4AllReturnCodes::ABORTRUN;
    out<<h->get_RunNumber()<<","<<h->get_EvtSequence()<<","<<id<<","<<sv->get_beam_crossing()<<","<<sv->get_x()<<","<<sv->get_y()<<","<<sv->get_z()<<","<<sv->size_tracks()<<std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
};
"""
def main():
    args=argparse.ArgumentParser()
    args.add_argument("--skip",type=int,default=0)
    first=args.parse_args().skip
    assert 0<=first<998
    nevt=998-first
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    sha=json.loads((batch/"plan.json").read_text())["sha"]
    for n in ("runHFreco_seed.sh","KFParticle_selections.C","Fun4All_LF_jet_seed.C"):
        assert sha[n]==hashlib.sha256((macros/n).read_bytes()).hexdigest()
    provenance=json.loads((lf/'analysis/out/data'/version/'inputs.json').read_text())
    with open(provenance['completed_lists']) as f:
        job,=[x for x in csv.DictReader(f,delimiter='\t') if x['run']=='79516' and x['first_segment']=='0']
    seed=Path(job['seed_list']).read_text().splitlines()[0]
    assert seed.endswith("ana591_2026p007_v001-00079516-00000.root")
    with (batch/job['host']/(job['job']+'.out')).open(errors='ignore') as f:
        assert '/release_new/new.13/' in f.read(3000)
    d=Path(tempfile.mkdtemp(prefix='jet_pv_79516_',dir=here/'out'))
    print("Session",d,flush=True)
    shutil.copyfile(macros/'KFParticle_selections.C',d/'KFParticle_selections.C')
    code=(macros/'Fun4All_LF_jet_seed.C').read_text()
    point='register_lfjet_vertex(vertexQAFile);'
    assert code.count(point)==1 and code.count('void Fun4All_LF_jet_seed(')==1
    part=code[:code.index(point)+len(point)].replace('void Fun4All_LF_jet_seed(',dump+'\nvoid Fun4All_LF_jet_seed(')
    part+="""
            se->registerSubsystem(new HostVertexDump());
            if(nSkip>0)se->skip(nSkip);
            const int status=se->run(nEvents);
            std::cout<<"HOST_REPLAY status "<<status<<" events "<<se->EventCounter()<<std::endl;
            se->End();
            delete se;
            gSystem->Exit(status==0?0:1);
        }
    }
}
"""
    (d/"Fun4All_LF_jet_seed.C").write_text(part)
    cmd=(macros/"runHFreco_seed.sh").read_text().split("if (( $#")[0].replace("-n new ","-n new.13 ")
    cmd+="""
    echo "RELEASE $OFFLINE_MAIN"
    [[ "$OFFLINE_MAIN" == */new.13 ]] || exit 2
    exec root.exe -l -b -q "$1"
    """
    (d/'input.json').write_text(json.dumps(dict(skip=first,events=nevt,source=job,seed=seed,release="new.13",sha=sha),indent=2))
    with (d/'replay.log').open('w') as f:
        rc=subprocess.run(['bash','--norc','-c',cmd,'ana591',f'Fun4All_LF_jet_seed.C({nevt},"{seed}","./",false,true,{first},false,"vertexQA.root")'],cwd=d,stdout=f,stderr=subprocess.STDOUT).returncode
    log=(d/'replay.log').read_text(errors='replace')
    print('Exit',rc, [x[:150] for x in log.splitlines() if 'HOST_REPLAY' in x or 'RELEASE ' in x][:3])
    if rc or 'HOST_REPLAY status 0 events ' not in log or not (d/'vertices.csv').exists():
        print([x[:170] for x in log.splitlines() if "error:" in x][:4],log[-700:])
        raise SystemExit(1)
    print("Passed vertices",len((d/'vertices.csv').read_text().splitlines())-1)

if __name__=='__main__':main()
