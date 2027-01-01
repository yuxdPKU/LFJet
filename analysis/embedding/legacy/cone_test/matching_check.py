#!/usr/bin/env python3
"""Diagnose the same track IDs in the fitted track map and the KFParticle daughter branches."""
from pathlib import Path
import csv,json,math,itertools,statistics,collections,sys,os
from audit import root,obs as unused,observations,hosts,tasks,read,targets,calculate,save,angle,like,baseline,records,out
def residual(u,h):
    return (u['pt']/h['pt']-1,u['eta']-h['eta'],angle(u['phi']-h['phi']))
rows=[]
for k in tasks:
    data=observations(k)
    truth=[list(map(float,r.split())) for r in (root/k/"truth.txt").read_text().splitlines()]
    for i,(a,h) in enumerate(zip(truth,hosts)):
        ev=int(h['event']);pid=int(a[1]);dau=targets(a)
        cand=data['reco']['pipi' if pid==310 else 'ppi'].get(ev,[])
        channel={'JC':'phi','PCp':'pc_plus_phi','PCm':'pc_minus_phi'}[k.split('_')[1]]
        score=calculate(data,ev,dau,pid,channel,h)
        for c in cand:
            if c['pid']!=pid:continue
            if any(u['bc']!=0 or not like(u,dau[u['q']])for u in c['legs']):continue
            dr=math.hypot(c['eta']-float(h['eta']),angle(c['phi']-float(h[channel])))
            rec=dict(task=k,event=ev,jet_pt=h['pt'],bit12=h['bit12'],pt=math.hypot(*a[6:8]),lxy=a[13],mass=c['mass'],reco_pt=c['pt'],reco_dr=dr,passed=score['same_cone'])
            failures=set()
            for u in c['legs']:
                key='pos' if u['q']==1 else 'neg'
                tr=data['tracks'][ev][u['id']];t=dau[u['q']]
                assert tr['q']==u['q']
                rec[key+'_id']=u['id'];rec[key+'_bc']=tr['bc']
                if tr['bc']!=0:failures.add("BC")
                for field,z,y,limit in zip(['dpt','deta','dphi'],residual(tr,t),residual(u,t),[.15,.03,.03]):
                    rec[key+'_track_'+field]=z;rec[key+'_kfp_'+field]=y
                    if abs(z)>=limit:failures.add(field)
                for label in ['mvtx','intt','tpc']:
                    rec[key+'_'+label]=u[label]
                    rec[key+'_track_'+label]=tr[label]
            rec['failed_at_track']=' '.join(sorted(failures)) or 'pass'
            rows.append(rec)
save('same_ids.csv',rows)
for tag,group in [('all',rows),('short',[r for r in rows if r['lxy']<=4.5]),('long',[r for r in rows if r['lxy']>4.5]),('selected',[r for r in rows if r['passed']])]:
    print('IDS',tag,len(group),len(set((r['task'],r['event']) for r in group)),dict(collections.Counter(x['failed_at_track'] for x in group)))
    for field in ['dphi','deta','dpt']:
        print('MEDIAN_MAX_ABS',tag,field,[round(statistics.median(max(abs(x[q+'_'+src+'_'+field])for q in ['pos','neg']) for x in group),5)for src in ['track','kfp']])
print('DIFFERING_CLUSTER_COUNTS',{field:sum(r[q+'_'+field]!=r[q+'_track_'+field] for r in rows for q in ['pos','neg'])for field in ['mvtx','intt','tpc']})
print('PASSES',[(r['task'],r['event'],round(r['mass'],6),round(r['lxy'],3),r['failed_at_track'])for r in rows if r['passed']])
print('HOSTS WITH PASSES',len(set(r['event']for r in rows if r['passed'])))
def med(a):return [round(z,5)for z in [min(a),statistics.median(a),max(a)]]
print('PV ABS vs BASE',med([abs(x['pv_delta_z']) for x in records if x['pv']]))
print('PV ABS vs DATA',med([abs(x['pv_delta_z']+float(hosts[x['slot']]['z'])-baseline['pvs'][x['event']])for x in records if x['pv']]))
print('HITS',{k:sum(z[k] for z in records)for k in ['mvtx','intt','tpc','overlap']})
