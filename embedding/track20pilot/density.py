"""Repeated-prefix benchmark on the same raw data, masks, and simulated hit records."""
from study import *
def make():
    assert (root/'truth.ok').exists()
    tasks=[]
    for s in sorted(set(f"s{int(r['segment']):05d}" for r in read(cases))):
        p=root/s;hosts=json.loads((p/'hosts.json').read_text())
        tag='KS_JC'
        for count in (1,8,16,32):
            r=root/f'density_{s}_{count}'
            r.mkdir()
            data=hosts[:count]
            assert len(data)==count
            (r/'hosts.json').write_text(json.dumps(data))
            physics(r,tag,data,{v['event']:int(v['slot'])for v in data})
            prep=root/('prep_'+s+'_DATA')
            src=prep/'pack.sh'
            dst=src.read_text()
            x=raw(int(s[1:]))
            a=r/P(x).name;a.symlink_to(prep/'raw.root')
            (r/'masks.dat').symlink_to(prep/'masks.dat')
            for key in ['slots.txt','hosts.dat']:
                (r/key).write_text('\n'.join((prep/key).read_text().splitlines()[:count])+'\n')
            (r/'Fun4All_LF_jet_seed.C').write_text(macro('B'))
            extra=int(int(data[0]['raw_entry'])!=0)
            src=head('B',count).replace('&& allowFirst','&& '+str(extra))
            src=once(src,'hits->GetEntries()!='+str(count)+')','hits->GetEntries()!='+str(len(hosts))+')')
            (r/'JetMerge.h').write_text(src)
            shutil.copyfile(root/'KFParticle_selections.C',r/'KFParticle_selections.C')
            dst=dst.replace('export LFJET_BASELINE=1','test -s sim.root')
            dst=once(dst,'jet_seed.C('+str(int((p/'entries.txt').read_text()))+',"'+x+'"','jet_seed.C('+str(count+extra)+',"'+str(a)+'"')
            dst=dst.split('test "$(wc')[0]+f"""test "$(wc -l < merge.csv)" -eq {count+1}
grep -q Finished reco.log
touch density.ok
"""
            (r/'density.sh').write_text(dst)
            tasks.append(r.name)
    launch(root,'density',tasks)
if __name__=='__main__':make()
