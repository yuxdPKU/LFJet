from pathlib import Path as P
import re,csv
root=P('/sphenix/tg/tg01/hf/yezhenyu/embedding')
track=set(int(r['run'])for r in csv.DictReader(open('run_density.csv')))
for base,maps,masks,tab in [('TrkEmbedding_shared','maps','masks','tables'),('20261213/TrkEmbedding/emb','lut','mask','shift')]:
 d=root/base;m=d/maps
 def runs(folder,rx):
    return {int(x[1])for p in folder.iterdir() if (x:=re.fullmatch(rx,p.name))and p.stat().st_size>0}
 plain=runs(m,r'fwd(\d+)_static_2026p007.root')
 dead=runs(d/masks,r'tpcdead_(\d+).txt')
 split=runs(m,r'fwd(\d+)_2026p007_segmap.txt')
 arr={}
 for run in split:
    blocks=[x.split()for x in (m/f'fwd{run}_2026p007_segmap.txt').read_text().splitlines() if x.strip() and not x.startswith('#')]
    if all((m/(x[2]+'.root')).is_file()and (m/(x[2]+'.root')).stat().st_size>0 for x in blocks):arr[run]=','.join(x[0]+'-'+x[1]for x in blocks)
 both=(plain|set(arr))&dead
 print(base,'plain',len(plain),'segmented',len(arr),'total',len(plain|set(arr)),'masks',len(dead),'both',len(both),'missing masks',sorted((plain|set(arr))-dead),'missing maps',sorted(dead-(plain|set(arr))),'extra',sorted(both-track),'track lacking',sorted(track-both))
 if base=='TrkEmbedding_shared':
    def tbl(f):return {int(a[0]):a[1] for s in (d/tab/(f+'_2026p007.txt')).read_text().splitlines()if (a:=s.split())and a[0].isdigit()}
    s,v=tbl('tpcshift'),tbl('vdrift')
    good=both&s.keys()&v.keys();print('shift',len(s),'drift',len(v),'ready',len(good),'exceptions',sorted(both-good),'segmaps',arr)
    print('run,in_track20,forward,mask,shift,vdrift,segments')
    for i in sorted(dead|plain|split|s.keys()|v.keys()):print(i,int(i in track),int(i in plain or i in arr),int(i in dead),s.get(i,''),v.get(i,''),arr.get(i,'').replace(',','|'),sep=',')
