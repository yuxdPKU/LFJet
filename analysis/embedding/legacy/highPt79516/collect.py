from pathlib import Path
from collections import Counter
import json,csv,re,statistics,zipfile,hashlib
out=Path('out/highPt79516')
allrows=[]; times=[];events=set()
for i in range(4):
 root=Path(Path(f'high79516_{i}/run_path.txt').read_text().strip())
 for stage in ('vertex','pack','simulate','reconstruct','analyze'):
    p=root/stage
    log=(p/'condor.log').read_text()
    times0=[int(y) for x in log.split('...\n') if 'Job terminated' in x for y in re.findall(r'TimeExecute \(s\)\s*:\s*(\d+)',x)]
    assert len(times0)==len(json.loads((p/'tasks.json').read_text()))
    times.append(dict(group=i,stage=stage,jobs=len(times0),seconds=sum(times0),mean=statistics.mean(times0),median=statistics.median(times0),max=max(times0)))
 for j in range(25):
    p=root/f'b{j:02d}'
    assert (p/'analyze.ok').is_file()
    rows=list(csv.DictReader((p/'responses.csv').open()))
    assert len(rows)==(630 if i==0 else 420)
    allrows.extend(rows)
    ids=set(x['event']for x in rows)
    assert len(ids)==35 and not events&ids
    events.update(ids)
assert len(events)==3500 and len(allrows)==47250
assert len(set((x['event'],x['task'],x['control'])for x in allrows))==47250
print('pass',[(j,sum(int(x['K']) for x in allrows if x['control']==j))for j in '01'])
with zipfile.ZipFile(out/'results.zip','w',compression=zipfile.ZIP_DEFLATED)as ar:
 for name,data in [('timing.csv',times),('records.csv',allrows)]:
    with (out/name).open('w')as f:
        w=csv.DictWriter(f,data[0].keys());w.writeheader();w.writerows(data)
    ar.write(out/name,name)
print(hashlib.sha256((out/'results.zip').read_bytes()).hexdigest())
