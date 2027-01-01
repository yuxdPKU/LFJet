#!/usr/bin/env python3
"""Freeze per-unit inputs. Run with the approved phase number."""
import csv,sys,os,json,hashlib,collections,random
from pathlib import Path as P
from mappings import resolve
from functools import lru_cache
os.umask(0o077)
root=P('/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01')
def read(f):
    with f.open()as g:return list(csv.DictReader(g))
def save(p,data):
    tmp=p.with_suffix('.tmp')
    with tmp.open('w')as g:
        wr=csv.DictWriter(g,list(data[0]));wr.writeheader();wr.writerows(data)
    tmp.replace(p)
@lru_cache(None)
def freeze(path):
    x=P(path).read_bytes()
    h=hashlib.sha256(x).hexdigest()
    p=root/'conditions'/P(path).name
    if not p.exists():p.write_bytes(x)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return str(p),h
def config(ex):
    run=int(ex['run']);segment=int(ex['segment'])
    cfg=resolve(run,segment);cfg['hash']={}
    for k in ('dead','map','si','tpc'):
        f,h=freeze(cfg[k])
        cfg['hash'][f]=h;cfg[k]=f
    uid=int(ex['unit'][1:])
    cfg.update(seed=196036100+uid,g4seed=209000000+uid*10,unit=ex['unit'],run=run,segment=segment,cohort=ex['cohort'],stage=ex['stage'])
    return cfg
def main(step):
    table=read(root/'selection/draw.csv')
    repl=collections.defaultdict(list)
    for p in sorted((root/'replacements').glob('replace_*.csv')):
        for row in read(p):repl[row['unit']].append(row)
    assert len(repl)==43
    for i,row in enumerate(table):
        if row['unit'] in repl:
            q=repl[row['unit']].pop(0)
            assert all(row[k]==q[k]for k in ['run','cohort','stage','unit'])
            table[i]=q
    assert not any(repl.values())
    assert len(set((r['run'],r['segment'])for r in table))==4093
    assert len(table)==125500 and len({(x['run'],x['event'])for x in table})==125500
    groups=collections.defaultdict(list)
    for row in table:
        row['truth_bin']=-1
        groups[row['stage'],row['cohort']].append(row)
    sets={('1','all'):[1800,1700,1800,1700,1700,1700,1800,1800],('3','all'):[1200]*8}
    sets['1','baryon']=[2000-x for x in sets['1','all']]
    if step>=2:
        for row in read(root/'stage2_quota.csv'):
            sets.setdefault(('2',row['cohort']),[0]*8)[int(row['truth_bin'])]=int(row['hosts'])
    for (stage,c),q in sets.items():
        labels=[i for i,n in enumerate(q) for _ in range(n)]
        random.Random('lfjet79529t20'+stage+c).shuffle(labels)
        assert len(labels)==len(groups[stage,c]),(stage,c,len(labels),len(groups[stage,c]))
        for row,k in zip(groups[stage,c],labels):row['truth_bin']=k
    vs={}
    for src in sorted((root/'selection').glob('pv_*.csv'))+sorted((root/'replacements').glob('pv_*.csv')):
        run=src.stem.split('_')[1]
        for pv in read(src):vs[run,pv['event']]=pv
    print('PV ready',len(vs),'of',len(table))
    units=collections.defaultdict(list)
    for row in table:
        k=(row['run'],row['event'])
        if k in vs:
            row.update(vs[k]);assert abs(float(row['z'])-float(row['jet_z']))<1e-4
        else:
            row.update({x:'' for x in 'x y z bc ntracks pv_entry svtx_key'.split()})
        if row['stage']==str(step):units[row['unit']].append(row)
    out=root/'units';out.mkdir(exist_ok=True)
    (root/'conditions').mkdir(exist_ok=True)
    ok=[];miss=[];invalid=[]
    for unit,rows in units.items():
        assert len(set((v['segment'],v['run'],v['stage'],v['cohort'])for v in rows))==1 and 0<len(rows)<=32
        if not rows[0]['z']:miss.append(unit);continue
        p=out/unit
        if unit in repl and (p/'events.csv').exists() and read(p/'events.csv')[0]['event']!=rows[0]['event']:
            assert not (p/'A.ok').exists() and not (p/'B.ok').exists()
            prev=root/'replacements'/('original_'+unit)
            assert not prev.exists()
            p.rename(prev)
        p.mkdir(exist_ok=True)
        try:cfg=config(rows[0])
        except Exception as e:
            invalid.append([unit,str(e)]);continue
        if (p/'events.csv').exists():
            assert read(p/'events.csv')==[{k:str(v) for k,v in row.items()}for row in rows]
            assert json.loads((p/'settings.json').read_text())==cfg
        else:
            save(p/'events.csv',rows)
            (p/'settings.json').write_text(json.dumps(cfg))
        ok.append(unit)
    print('units',len(units),'ready',len(ok),'missing PV',len(miss),'invalid',len(invalid),invalid[:5])
    (root/f'units{step}.txt').write_text(''.join(x+'\n'for x in ok))
    (root/f'issues{step}.json').write_text(json.dumps(invalid))
    save(root/'manifest.csv',table)
    assert not invalid and not miss
if __name__=='__main__':main(int(sys.argv[1]))
