from study import *
jobs=[]
for p in folders:
    name="prep_"+p.name+"_DATA"
    orig=root/name
    fresh=root/("snapshot_"+p.name)
    fresh.mkdir()
    for filename in ["JetMerge.h","Fun4All_LF_jet_seed.C","KFParticle_selections.C","hosts.dat","hosts.json","slots.txt"]:
        shutil.copyfile(orig/filename,fresh/filename)
    sh=once((orig/'pack.sh').read_text(),'Fun4All_LF_jet_seed.C(0,','Fun4All_LF_jet_seed.C(1000,')
    (fresh/'snapshot.sh').write_text(sh.replace('touch pack.ok','touch snapshot.ok'))
    jobs.append(fresh.name)
launch(root,'snapshot',jobs)
