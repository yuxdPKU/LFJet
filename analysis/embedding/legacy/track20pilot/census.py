from pathlib import Path
import csv,ROOT,statistics,collections,json,os
ROOT.gROOT.SetBatch(True)
out=Path('run_density.csv')
original=Path('../out/track20_count_WK9Uu6')
with out.open('w') as g:
 writer=csv.writer(g);writer.writerow(['run','N','gt10','blocks','q10','median','q90','lt8','lt16','lt32','lt48','lt64','segment_map','shift'])
 cal=Path('/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared')
 sh={int(a[0]):int(a[1])for r in (cal/'tables/tpcshift_2026p007.txt').read_text().splitlines() if (a:=r.split())and a[0].isdigit()}
 for row in csv.DictReader((original/'counts.csv').open()):
    run=int(row['run'])
    f=ROOT.TFile.Open(str(original/f'hosts_{run}.root'));t=f.Get('hosts')
    n=t.GetEntries();t.SetEstimate(n+1)
    assert t.Draw('event_id','','goff')==n==int(row['hosts5'])
    v=t.GetV1();c=collections.Counter(int(v[j])//1000 for j in range(n));f.Close()
    q=statistics.quantiles(c.values(),n=10)
    cfg=cal/f'maps/fwd{run}_2026p007_segmap.txt'
    assert (cal/f'masks/tpcdead_{run}.txt').is_file() and (cfg.is_file() or (cal/f'maps/fwd{run}_static_2026p007.root').is_file())
    writer.writerow([run,n,row['hosts10'],len(c),q[0],q[4],q[8],*[sum(h for h in c.values()if h<k)for k in (8,16,32,48,64)],int(cfg.is_file()),sh[run]])
    g.flush()
print(out.read_text())