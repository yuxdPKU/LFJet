from pathlib import Path as P
import json,csv,sys,os,time,collections,subprocess
from mappings import raw_path
root=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01')
def calo(i,s):
 return P('/sphenix/lustre01/sphnxpro/production/run3pp/physics/pro001_pcdb001_v001/DST_CALOFITTING')/f'run_{i//100*100:08d}_{i//100*100+100:08d}'/f'DST_CALOFITTING_run3pp_pro001_pcdb001_v001-{i:08d}-{s//100:05d}.root'
def main():
 keys={a['unit']:a for a in csv.DictReader((root/'selection/draw.csv').open())};paths={}
 for u,h in keys.items():
    i=int(h['run']);s=int(h['segment']);paths[u]=(raw_path(i,s),calo(i,s))
 remaining=sorted(set(str(p)for pair in paths.values() for p in pair))
 results={}
 for j in range(0,len(remaining),50):
    files=remaining[j:j+50]
    data=subprocess.check_output(['lfs','getstripe','-i',*files],text=True).split()
    if len(data)==len(files)*2:data=data[1::2]
    assert len(data)==len(files),(files[0],data[:4],len(data))
    results.update(zip(files,map(int,data)))
 with (root/'stripes.csv').open('w')as g:
    wr=csv.writer(g);wr.writerow(['unit','stage','run','segment','raw','calo'])
    for u,(a,b)in paths.items():
        h=keys[u];wr.writerow([u,h['stage'],h['run'],h['segment'],results[str(a)],results[str(b)]])
 print(collections.Counter((x['stage'],x['raw']=='700',x['calo']=='700')for x in csv.DictReader((root/'stripes.csv').open())))
if __name__=='__main__':main()
