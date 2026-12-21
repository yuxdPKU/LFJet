#!/usr/bin/env python3
"""Read existing Run 29 lists and freeze per-node Condor tables. Never submit."""
import argparse
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path
sys.dont_write_bytecode = True
from submit_run29 import CONTROL, PROJECT, LISTS, write_items
from run_segment import PHYSICAL_SAMPLES

def digest(raw):
    return hashlib.sha256(raw).hexdigest()

def prepare(samples):
    import fcntl
    with (CONTROL/'monitor'/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        hashes = CONTROL/'lists.sha256.json'
        inventory = json.loads(hashes.read_text()) if hashes.exists() else {}
        tables = {}
        for name in samples:
            paths = [PROJECT/'list_run29'/name/fn for fn,_ in LISTS.values()]
            missing = [str(f) for f in paths if not f.is_file()]
            if missing:
                raise SystemExit("Missing input lists: " + ", ".join(missing))
            before = {name+'/'+p.name:digest(p.read_bytes()) for p in paths}
            for first in (0,5000):
                key = f"{name}_{first:06d}.tsv"
                with tempfile.TemporaryDirectory() as tmp:
                    dest = Path(tmp)/key
                    write_items(name,range(first,first+5000),dest)
                    raw = dest.read_bytes()
                    rows = raw.splitlines()
                    if len(rows)!=5000 or not all(len(row.split())==7 and int(row.split()[0])==i for i,row in enumerate(rows,first)):
                        raise ValueError(key)
                    table = CONTROL/'inputs'/key
                    if table.exists() and table.read_bytes()!=raw:
                        raise ValueError("Existing table differs: "+key)
                    tables[table] = raw
                    inventory[key] = digest(raw)
            if before != {name+'/'+p.name:digest(p.read_bytes()) for p in paths}:
                raise ValueError("Lists changed during preparation: "+name)
            inventory.update(before)
        for table,raw in tables.items():
            if not table.exists():
                with table.open('xb') as f:
                    f.write(raw)
                table.chmod(0o444)
        with tempfile.NamedTemporaryFile(dir=CONTROL,delete=False) as f:
            f.write((json.dumps(inventory,sort_keys=True,indent=2)+'\n').encode())
            os.fchmod(f.fileno(),0o444)
        os.replace(f.name,hashes)
        print('Prepared',len(tables),'tables for',', '.join(samples))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('samples',nargs='+',choices=tuple(PHYSICAL_SAMPLES))
    prepare(ap.parse_args().samples)
