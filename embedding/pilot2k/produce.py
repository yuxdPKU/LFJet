#!/usr/bin/env python3
"""Prepare the skim replay in a private directory on the assigned worker."""
from study import *
from check_truth import check
from collections import Counter
def group(index):
    return root/f'b{index:02d}'
def verify():
    table=read(cases)
    assert len({x['event']for x in table})==len(table)==2000
    rows=[]
    for i in range(40):
        b=group(i)
        check(b)
        data=json.loads((b/'plan.json').read_text())
        hosts=read(b/'common/selected.csv')
        assert len(data)==450
        for r in data:
            h=hosts[r['slot']]
            assert 0<r['pshort']<1 and r['lxy']<=4.5
            rows.append(dict(batch=i,gt10=int(h['gt10']),**r))
    assert len({(r['event'],r['task'])for r in rows})==len(rows)==18000
    counts=Counter((r['gt10'],r['task'],r['bin'])for r in rows)
    assert len(counts)==144 and set(counts.values())=={125}
    with (root/'injections.csv').open('w')as g:
        wr=csv.DictWriter(g,rows[0]);wr.writeheader();wr.writerows(rows)
    print('Verified truth records',len(rows),flush=True)
    (root/'truth.ok').touch()
def prepare(s,tag):
    assert re.fullmatch('s[0-9]{5}',s)
    assert (root/'truth.ok').exists()
    hosts=json.loads((root/s/'hosts.json').read_text())
    assert len({r['batch']for r in hosts})==1
    tags=json.loads((group(int(hosts[0]['batch']))/'tasks.json').read_text())+['DATA']
    assert tag in tags
    path=root/('B_'+s+'_'+tag)
    if (path/'full.ok').exists():return
    if path.exists():
        os.rename(path,root/(path.name+'.incomplete.'+str(time.time_ns())))
    assert (root/('prep_'+s+'_DATA')/'pack.ok').exists()
    lookup={r['event']:int(r['slot'])for r in hosts}
    k=job(root/s,'B',tag,'full',lookup)
    assert root/k==path
    os.chdir(path)
    os.execv('/bin/bash',['bash','--norc','./full.sh'])
def make(s,tag,stage):
    key=stage+'_'+s+'_'+tag
    p=root/key
    p.mkdir()
    tags=tag.split('+')
    lines=['#!/bin/bash','set -eu','umask 077']
    for t in tags:
        lines.append(f'/usr/bin/python3 -B {base}/produce.py run {s} {t}')
        lines.append(f'test -f {root}/B_{s}_{t}/full.ok')
    lines.append('touch '+stage+'.ok')
    (p/(stage+'.sh')).write_text('\n'.join(lines)+'\n')
    return key
if __name__=='__main__':
    os.umask(0o077)
    cmd=sys.argv[1]
    if cmd=='run':prepare(*sys.argv[2:])
    elif cmd=='verify':verify()
    elif cmd=='qa':
        jobs=[]
        for i in range(40):
            p=group(i)
            (p/'analyze.sh').write_text(f"""#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.13 >/dev/null || exit 1
set -e
python3 -B {base}/audit.py
touch analyze.ok
""")
            jobs.append(p.name)
        launch(root,'analyze',jobs)
    elif cmd=='start':
        assert (root/'truth.ok').exists()
        stage=sys.argv[2];tags=sys.argv[3].split(',')
        table=read(cases)
        folders=sorted({'s%05d'%int(x['segment']) for x in table})
        if len(sys.argv)>4:folders=[s for s in folders if s in sys.argv[4:]]
        jobs=[]
        for s in folders:
            assert (root/('prep_'+s+'_DATA')/'pack.ok').exists()
            for g in tags:
                remaining=[t for t in g.split('+')if not (root/('B_'+s+'_'+t)/'full.ok').exists()]
                if remaining:jobs.append(make(s,'+'.join(remaining),stage))
        print('Prepared',len(jobs),flush=True)
        if jobs:
            if stage.startswith('reconstruct'):
                from long_launch import launch as launch_long
                launch_long(root,stage,jobs)
            else:launch(root,stage,jobs)
