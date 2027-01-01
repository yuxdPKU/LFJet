#!/usr/bin/env python3
import csv,sys,math,json
from pathlib import Path
def check(root):
    hosts=list(csv.DictReader((root/'common/selected.csv').open()))
    plan=json.loads((root/"plan.json").read_text())
    results={}
    norm=math.hypot
    for task in json.loads((root/'tasks.json').read_text()):
        rows=[list(map(float,s.split())) for s in (root/task/'truth.txt').read_text().splitlines()]
        goals=[r for r in plan if r['task']==task]
        assert len(rows)==len(goals)==len(hosts)>0 and (root/task/'simulate.ok').exists()
        for i,(a,h,s) in enumerate(zip(rows,hosts,goals)):
            assert len(a)==23 and all(math.isfinite(x) for x in a)
            assert a[:3]==[i,s['pid'],1] and int(h['event'])==s['event'] and s['slot']==i
            pid=s['pid'];m=.497611 if pid==310 else 1.115683
            assert (a[15],a[19])=={310:(211,-211),3122:(2212,-211),-3122:(-2212,211)}[pid]
            pt=norm(*a[6:8]);eta=math.asinh(a[8]/pt);phi=math.atan2(a[7],a[6])
            dphi=lambda v:math.remainder(v,2*math.pi)
            ax=float(h[{'JC':'phi','PCp':'pc_plus_phi','PCm':'pc_minus_phi'}[task.split('_')[1]]])
            assert norm(eta-float(h['eta']),dphi(phi-ax))<.4 and abs(eta)<1.1 and .3<pt<6
            assert max(abs(pt-s['pt']),abs(eta-s['eta']),abs(dphi(phi-s['phi'])),abs(a[13]-s['lxy']),abs(a[12]*.0299792458-s['ct']))<1e-10
            prob=-math.expm1(-4.5*m/(pt*(2.6844 if pid==310 else 7.89)))
            assert 0<=a[13]<=4.5 and max(abs(a[14]-prob),abs(s['pshort']-prob))<1e-10
            assert max(abs(a[j+3]-float(h[c])) for j,c in enumerate('xyz'))<1e-10
            assert max(abs(a[j+9]-a[j+3]-s['ct']*a[j+6]/m) for j in range(3))<1e-10
            assert max(abs(a[6+j]-a[16+j]-a[20+j]) for j in range(3))<1e-10
            E=sum(norm(*a[k+1:k+4],.13957039 if abs(a[k])==211 else .93827209) for k in (15,19))
            assert abs(E-norm(*a[6:9],m))<1e-10
            if task.endswith('_JC') or task.split('_')[0]+'_JC' not in results:continue
            jc=results[task.split('_')[0]+'_JC'][i]
            for j in (6,9,16,20):
                offset=a[3:6] if j==9 else [0.,0.,0.]
                x,y,z=[jc[j+k]-offset[k] for k in range(3)]
                mult=1 if s['rotation']>0 else -1
                assert max(abs(a[j+k]-offset[k]-target) for k,target in enumerate([-mult*y,mult*x,z]))<1e-10
        results[task]=rows

    assert 1<=len(results)<=9
if __name__=='__main__':check(Path(sys.argv[1]))
