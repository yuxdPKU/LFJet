"""Merge per-run VertexQA histograms, validating the input runs before writing."""
import argparse
import csv
import subprocess as sp
from pathlib import Path


def read_runs(src, run_list=None):
    manifest = run_list if run_list is not None else src / 'runs.txt'
    if run_list is not None or manifest.exists():
        runs = manifest.read_text().split()
        if not runs or any(not r.isascii() or not r.isdecimal() or int(r) <= 0 for r in runs):
            raise ValueError(f"Invalid or empty run list {manifest}")
        if len(set(map(int, runs))) != len(runs):
            raise ValueError(f"Duplicate run in {manifest}")
        return runs

    # Some productions keep the run list with DAGMan on GPFS.
    def available(prefix):
        return {p.stem[len(prefix):] for p in src.glob(prefix + '*.root')
                if p.is_file() and p.stem[len(prefix):].isdecimal()}
    vertices = available('all_vertex_qa_')
    jets = available('all_jet_reco_')
    if not vertices or vertices != jets:
        raise ValueError(f"Missing or unpaired vertex/jet inputs in {src}: {sorted(vertices ^ jets)}")
    return sorted(vertices, key=int)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--run-list", type=Path, help="Explicit run list (default: src/runs.txt or paired ROOT inputs)")
    args = parser.parse_args()
    src, work, dest = args.src, args.work, args.dest
    runs = read_runs(src, args.run_list)
    for r in runs:
        for path in (work / f"v{r}.root", src / f"all_vertex_qa_{r}.root", src / f"all_jet_reco_{r}.root"):
            if not path.is_file():
                raise FileNotFoundError(path)
    import ROOT as R
    R.gROOT.SetBatch(True)
    dest.mkdir(parents=True,exist_ok=True)
    files=[];stats=[]
    for r in runs:
        path=work/f'v{r}.root'
        f=R.TFile.Open(str(path));assert f and not f.IsZombie() and not f.TestBit(R.TFile.kRecovered)
        values=[int(f.Get('flow').GetBinContent(j)) for j in range(1,6)]+[int(f.Get('type').GetBinContent(j))for j in range(1,4)]
        assert sum(values[-3:])==values[3] and values[3]<=values[2]<=values[1]<=values[0]
        for ch,tr,i in [('vertex_qa','VertexQA',0),('jet_reco','jettree',3)]:
            g=R.TFile.Open(str(src/f'all_{ch}_{r}.root'))
            assert g.Get(tr).GetEntries()==values[i],(r,tr,values)
            g.Close()
        files.append(str(path));stats.append([r]+values)
        f.Close()
    with open(dest/'runs.csv','w') as f:
        w=csv.writer(f);w.writerow('run all bc0 eligible selected paired paired_check unpaired_with_mbd no_finite_mbd'.split());w.writerows(stats)
    sp.run(['hadd','-f',str(dest/'vertexQA.root'),*files],stdout=sp.DEVNULL,check=True)
    R.gROOT.LoadMacro(str(Path(__file__).with_name('plot_vertex.C')))
    R.plot_vertex(str(src),str(dest),0)
    print('total',list(map(sum,zip(*(x[1:]for x in stats)))))
    assert len(list(dest.glob("*.png")))==11


if __name__ == '__main__':
    main()
