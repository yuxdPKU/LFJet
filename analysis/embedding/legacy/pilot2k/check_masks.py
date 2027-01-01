#!/usr/bin/env python3
"""Verify each selected background against the manifest and the previous 52 masks."""
from study import *
from collections import Counter
rows=read(cases)
old=P((w/'io20/current.txt').read_text().strip())
checks={r['event']:r for r in read(old/'verified_masks.csv')}
lookup={r['event']:r for r in rows}
masks=[];prev=0;slots=0;rawsize=0
for segment in sorted({int(h['segment'])for h in rows}):
    p=root/f'prep_s{segment:05d}_DATA'
    assert (p/'pack.ok').is_file() and (p/'raw.root').stat().st_size>0
    rawsize+=(p/'raw.root').stat().st_size
    merged=read(p/'merge.csv')
    slots+=len(merged)+int(not any(int(m['entry'])==0 for m in merged))
    for r in merged:
        h=lookup[r['seq']]
        assert (r['bco'],r['entry'],int(r['slot']),segment)==(h['bco'],h['raw_entry'],int(h['slot']),int(h['segment']))
        if r['seq'] in checks:
            assert r['mask_keys']==checks[r['seq']]['keys']
            prev+=1
        masks.append(dict(run=h['run'],segment=segment,event=h['event'],entry=r['entry'],bco=r['bco'],n_dead=r['intt_dead'],keys=r['mask_keys']))
assert len(masks)==2000 and {r['event'] for r in masks}==set(lookup) and prev==52
with (root/'mask_qa.csv').open('w') as g:
    wr=csv.DictWriter(g,masks[0]);wr.writeheader();wr.writerows(masks)
print('masks',len(masks),'previous overlap',prev,'slots',slots,'raw bytes',rawsize,'inactive',Counter(int(m['n_dead'])for m in masks))