from pathlib import Path as P
import sys,os,csv,json,statistics,math,collections,datetime,re
def read(p):
    with p.open()as f:return list(csv.DictReader(f))
def tot(rows,k):return sum(float(t[k])for t in rows)
def median(rows,k):return statistics.median(float(t[k])for t in rows)
def phase(p):
    actions=collections.defaultdict(dict)
    for v in (p/'condor.log').read_text().splitlines():
        g=re.match(r'(000|001|005) \(\d+\.(\d+)\.000\) (\d+-\d+-\d+ \d+:\d+:\d+)',v)
        if g:actions[g[2]][g[1]]=datetime.datetime.fromisoformat(g[3])
    return dict(tasks=len(actions),elapsed=(max(j['005']for j in actions.values())-min(j['000'] for j in actions.values())).total_seconds(),
                median_wait=statistics.median((j['001']-j['000']).total_seconds()for j in actions.values()))
dir=P(sys.argv[1]).resolve()
root=dir.parent
orig=P((P(__file__).parent/'current.txt').read_text().strip())
checks=read(dir/'checks.csv');rec=read(dir/'probes.csv');prep=read(dir/'preparation.csv')
stats={}
summary={}
table=[]
for m in 'ABC':
    ss=[r for r in checks if r['mode']==m]
    stats[m]=dict(tasks=len(ss),cpu=tot(ss,'cpu'),wall=tot(ss,'wall'),cpu_median=median(ss,'cpu'),wall_median=median(ss,'wall'),
                  bytes_read=tot(ss,'bytes_read'),peak_mib=max(float(r['rss_kb'])for r in ss)/1024,filesystem_inputs=tot(ss,'fs_in'),
                  ntracks=tot(ss,'track_count'),kfp_rows=tot(ss,'kfp_rows'),prop_fail=tot(ss,'n_acts_fail'))
    for key in ('merge','hit_keys','tracks','tracked','acts','selected_pv','kfp_equal','match_equal'):
        stats[m][key]=int(tot(ss,key))
    for ctrl in ('0','1'):
        r=[x for x in rec if x['mode']==m and x['control']==ctrl]
        matching=('pair','silicon','kfp','final','linked')
        summary[m+ctrl]={'n':len(r),**{k:int(tot(r,k)) for k in matching}}
        for channel in sorted(set(x['task']for x in r)):
            subset=[x for x in r if x['task']==channel]
            table.append(dict(mode=m,control=ctrl,task=channel,n=len(subset),**{k:int(tot(subset,k))for k in matching}))
stats['preparation']=dict(tasks=len(prep),cpu=tot(prep,'cpu'),wall=tot(prep,'wall'))
found={s:phase(orig/s) for s in ('vertex','snapshot','simulate') if (orig/s/'condor.log').exists()}
if (root/'full/condor.log').exists():found['full']=phase(root/'full')
data=dict(rates=stats,summary=summary,stages=found)
(dir/'audit.json').write_text(json.dumps(data,indent=1))
with (dir/'breakdown.csv').open('w')as f:
    writer=csv.DictWriter(f,list(table[0]));writer.writeheader();writer.writerows(table)
print(json.dumps(data))
