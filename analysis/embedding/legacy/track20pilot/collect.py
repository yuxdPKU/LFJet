from study import *
import math,statistics as st,zipfile,tempfile
dest=P(tempfile.mkdtemp(prefix='validated_',dir=root))
print(dest)
def save(name,data):
    with (dest/name).open('x')as f:
        wr=csv.DictWriter(f,data[0]);wr.writeheader();wr.writerows(data)
def timeof(p):
    t=(p/'timing.txt').read_text()
    fields=re.search('Elapsed .*?: ([0-9.:]+)',t)[1].split(':')
    return sum(60**i*float(k) for i,k in enumerate(reversed(fields))),int(re.search('Maximum resident.*?: (\\d+)',t)[1])/1024
def prefix(p,q,filename):
    u=(p/filename).read_bytes();v=(q/filename).read_bytes()
    return bool(u) and v.startswith(u)
measures=[];pvs=[];data=[]
for i in range(6):
    b=root/f'b{i:02}'
    h=read(b/'common/selected.csv')
    s='s%05d'%int(h[0]['segment']);targets={int(k['event']):k for k in h}
    n=len(h);data.extend(read(b/'responses.csv'))
    ref=root/('B_'+s+'_KS_JC')
    for tag in json.loads((b/'tasks.json').read_text())+['DATA']:
        p=root/('B_'+s+'_'+tag)
        assert (p/'full.ok').exists()
        for r in read(p/'selected_pv.csv'):
            ev=int(r['event'])
            pvs.append(dict(seg=s,event=ev,probe=tag,orig_z=targets[ev]['z'],z=r['z'],dz=float(r['z'])-float(targets[ev]['z'])))
        elapsed,mem=timeof(p)
        measures.append(dict(segment=s,hosts=n,tag=tag,wall=elapsed,rss=mem,merge='',hits='',tracks='',acts='',pv=''))
    for m in (1,8,16,32):
        p=root/f'density_{s}_{m}'
        assert (p/'density.ok').exists()
        elapsed,mem=timeof(p)
        ok=[prefix(p,ref,f+'.csv')for f in ['merge','hit_keys','tracks','acts','selected_pv']]
        measures.append(dict(segment=s,hosts=m,tag='prefix',wall=elapsed,rss=mem,**dict(zip(['merge','hits','tracks','acts','pv'],ok))))
assert len(data)==len({(r['event'],r['task'],r['control'])for r in data})==4824
save('records.csv',data);save('timing.csv',measures);save('vertices.csv',pvs)
stages=[]
for tag in ['pack','simulate','reco','density','analyze']:
    p=root/tag
    times=[int(y) for x in (p/'condor.log').read_text().split('...\n') if 'Job terminated' in x for y in re.findall(r'TimeExecute \(s\)\s*:\s*(\d+)',x)]
    stages.append(dict(stage=tag,jobs=len(times),seconds=sum(times),mean=st.mean(times),median=st.median(times),minimum=min(times),maximum=max(times)))
print(stages)
save('stages.csv',stages)
for g in [0,1]:
 print(g,[sum(int(r[k])for r in data if int(r['control'])==g) for k in ['T','M','S','K','KFP','common','amb']])
print('pv',len(pvs),'same',[sum(bool(r[k])for r in measures)for k in ['merge','hits','tracks','acts','pv']])
with zipfile.ZipFile(dest/'qa.zip','x',zipfile.ZIP_DEFLATED)as z:
 for f in dest.glob('*.csv'):z.write(f,f.name)
print(hashlib.sha256((dest/'qa.zip').read_bytes()).hexdigest())
