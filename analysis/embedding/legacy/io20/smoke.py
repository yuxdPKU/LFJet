from study import *
stage=sys.argv[1]
seg=int(sys.argv[2])
path=root/f'prep_s{seg:05d}_DATA'
assert "EMBMERGE2 events 1000 " in (path/'reco.log').read_text()
finish(path)
dispatch(stage,sys.argv[3],[seg],['DATA'])
