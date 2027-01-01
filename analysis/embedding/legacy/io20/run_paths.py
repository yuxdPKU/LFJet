#!/usr/bin/env python3
from study import *
from check_truth import check
if __name__=='__main__':
    os.umask(0o077)
    check(root)
    names=json.loads((root/'tasks.json').read_text())+['DATA']
    test=sys.argv[1];modes=sys.argv[2]
    seg=[int(p.name[1:])for p in folders]
    if len(sys.argv)>3:seg=list(map(int,sys.argv[3:]))
    assert all(m in 'ABC' for m in modes)
    if modes!='A':
        for n in seg:
            prep=root/f'snapshot_s{n:05d}'
            assert (prep/'masks.dat').is_file()
    dispatch(test,modes,seg,names)
