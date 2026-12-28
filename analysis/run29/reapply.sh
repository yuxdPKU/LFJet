#!/usr/bin/env bash
# Recalculate the Run 29 data products using a frozen MC snapshot.
# Existing output directories are compared, never overwritten. Use --dest for a new review directory.
set -eo pipefail
analysis=/sphenix/user/xyu3/LFJet/analysis
# Called only under the bounded run29.sh worker.
set -eu
ulimit -c 0
exec python3 -B - "$analysis" "$@" <<'PY'
import argparse, csv, datetime, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
analysis=Path(sys.argv[1])
# Match the published fit selection before applying any Run 29 factors.
version = os.environ.get('LFJET_DATA_VERSION')
if not version:
    version = 'run3pp_ana591_final_20261221' if (analysis/'out/data/run3pp_ana591_final_20261221/run3pp/calofitting/fit/eta07_published.json').is_file() else 'run3pp_ana591_preliminary_20261221'
if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', version):
    raise ValueError('Invalid LFJET_DATA_VERSION')
data=analysis/'out/data'/version/'run3pp'
if not (data/'fit').is_dir() and (data/'calofitting/fit').is_dir():
    data=data/'calofitting'  # Read older published versions in place.
p=argparse.ArgumentParser(prog='reapply.sh',description='Apply frozen eta07_z10 factors to Run 3 pp R04 data fits. Existing destinations are compared in place.')
p.add_argument('snapshot',help='full_40000, or the current analysis directory')
p.add_argument('--dest',type=Path,help='separate output directory for independent review')
p.add_argument('--fits',type=Path,default=data/'fit/R04',help='R04 root files and Kshort_PC, Lambda_PC')
p.add_argument('--inclusive',type=Path,default=data/'fit/inclusive/BC0',help='BC0 Kshort_Inclusive and Lambda_Inclusive')
p.add_argument('--br-ks',type=float,default=.692)
p.add_argument('--br-lambda',type=float,default=.641)
p.add_argument('--jet-group',choices=('all',),default='all')

args=p.parse_args(sys.argv[2:])
if args.br_ks != .692 or args.br_lambda != .641:
    p.error('Run 29 final calculations require BR(Kshort)=0.692 and BR(Lambda)=0.641')
given=Path(args.snapshot)
tag=given.parent.name if given.name=='eta07_z10_20261226_59b481c9' else given.name
if not re.fullmatch('full_40000',tag):
    p.error('Invalid Run 29 snapshot')
mc=analysis/'out/MC/run29'/tag/'eta07_z10_20261226_59b481c9'
if str(given)!=tag and given.resolve() not in (mc.resolve(),mc.parent.resolve()):
    p.error('Unexpected snapshot directory')
fit=args.fits.absolute()
inc=args.inclusive.absolute()
target=(args.dest or data/'corrected/R04'/('run29_'+tag+'_eta07_z10_59b481c9')).absolute()
if target.is_symlink() or (target.exists() and not target.is_dir()):
    p.error('Unsafe output destination')
for source in [analysis/'out/MC',data/'fit',data/'matching',data/'ratio',data/'plot',fit,inc]:
    if target.resolve().is_relative_to(source.resolve()):
        p.error('Data products must be written outside MC, fits, matching, ratio and QA directories')
def sha(path):
    digest=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):digest.update(block)
    return digest.hexdigest()
def required(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty input {path}')
    return path
def run(cmd,cwd):
    subprocess.run(list(map(str,cmd)),cwd=cwd,check=True)
def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
def table(file,count):
    with required(file).open(newline='') as f:
        rows=list(csv.DictReader(f))
    if len(rows)!=count or any(None in r for r in rows):
        raise ValueError(f'Invalid row count or shape in {file}')
    return rows
def compare(a,b,count):
    old,new=table(a,count),table(b,count)
    if old==new:return
    for i,(x,y) in enumerate(zip(old,new),start=2):
        if x.keys()!=y.keys():raise ValueError(f'Different columns in {b}')
        for k,v in x.items():
            if v==y[k]:continue
            try:
                if math.isclose(float(v),float(y[k]),rel_tol=1e-8,abs_tol=1e-9):continue
            except (ValueError,TypeError):pass
            raise ValueError(f'Changed value in {b} at row {i} column {k}: {v!r} -> {y[k]!r}')
def inputs():
    files=[fit/'ks_fits.root',fit/'lambda_fits.root']
    for h in ('Kshort','Lambda'):
        files.extend([fit/(h+'_PC')/'extra_data_fits.csv', inc/(h+'_Inclusive')/'extra_data_fits.csv'])
    files.extend(mc/'tables'/(k+'.csv') for k in ('factors','bins','response','closure','fit_closure'))
    files.extend(analysis/'run29/mc'/k for k in ('lfjet_mc','post_data','report_panels'))
    return {str(f):sha(required(f)) for f in files}
required(mc/'analysis_complete_utc.txt')
checksums=inputs()
provenance=json.loads(required(mc/'tables/provenance.json').read_text())
if 'eta07_z10' not in provenance['selection'] or provenance['input_events']!=40000000 or provenance['segments']!=40000:
    raise RuntimeError('Incomplete or wrong full Run 29 correction inputs')
marker=json.loads(required(data/'fit/eta07_published.json').read_text())
if marker.get('variant')!='eta07_z10' or marker.get('pv_abs_max_cm')!=10 or marker.get('pv_branch')!='primary_vertex_z':
    raise RuntimeError('Wrong PV data selection')
for f,expected in marker['sha256'].items():
    if checksums.get(str(data/'fit'/f))!=expected:
        raise RuntimeError('Changed fit file '+f)
started=stamp()
target.parent.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory(prefix='.reapply-'+tag+'-',dir=target.parent) as scratch:
    tmp=Path(scratch)
    work=tmp/'root'
    out=tmp/'publish'
    for folder in [work/'fit',work/'tables',work/'artwork',tmp/'data_fits',out/'tables',out/'checks',out/'log']:
        folder.mkdir(parents=True)
    for h in ('Kshort','Lambda'):
        for parent,channel,folder in ((fit,h+'_PC',work/'fit'),(inc,h+'_Inclusive',tmp/'data_fits')):
            d=folder/channel
            d.mkdir()
            shutil.copyfile(parent/channel/'extra_data_fits.csv',d/'extra_data_fits.csv')
    for k in ('bins','response','closure','fit_closure'):
        shutil.copyfile(mc/'tables'/(k+'.csv'),work/'tables'/(k+'.csv'))
    core=analysis/'run29/mc'
    command=core/'lfjet_mc'
    for name,cmd in (
        ('data_correction',[command,'apply','--ks-fits',fit/'ks_fits.root','--lambda-fits',fit/'lambda_fits.root','--factors',mc/'tables/factors.csv','--br-ks','0.6920','--br-lambda','0.641','--jet-group','all','--output','tables/corrected_data.csv']),
        ('validate_extra',[core/'post_data',work]),
        ('figures',[command,'figures','--input-dir','tables','--output-dir',work]),
        ('data_panels',[core/'report_panels','data','tables','artwork'])):
        run(cmd,work)
        (out/'checks'/(name+'.done')).write_text(stamp()+'\n')
    contract={'tables/corrected_data.csv':24,'tables/extra_data_fits.csv':120,'artwork/extra_corrected_data.csv':40,'artwork/final_ratio_points.csv':48}
    for k,num in contract.items():
        rows=table(work/k,num)
        if k=='tables/corrected_data.csv':
            if {(r['jet'],int(r['bin'])) for r in rows}!={(j,b) for j in ('pt5_inf','pt5_10','pt10_inf') for b in range(8)}:
                raise ValueError('Incomplete jet or V0 bin coverage')
            if not all('abs(eta_jet)<=0.7' in r['region_selection'] and 'abs(eta_V0)<1.1' in r['region_selection'] and len(r['input_runs'].split())==50 and r['sample']=='nominal' for r in rows):
                raise ValueError('Data selection mismatch')
        if target.exists():compare(target/k,work/k,num)
    for k in ('corrected_yields','ratio','artwork'):
        (work/k).rename(out/k)
    for k in ('corrected_data.csv','extra_data_fits.csv'):
        shutil.copy2(work/'tables'/k,out/'tables'/k)
    for f in [out/'tables/corrected_data.csv',out/'artwork/extra_corrected_data.csv',out/'artwork/final_ratio_points.csv']:
        shutil.copy2(f,out/'ratio'/f.name)
    shutil.copy2(out/'tables/corrected_data.csv',out/'corrected_yields/corrected_data.csv')
    for suffix in ('png','pdf','root'):
        files=list((out/'artwork').glob('v0_*.'+suffix))
        if len(files)!=7:raise ValueError(f'Expected 7 data panels in {suffix}')
        for f in files:required(f)
    for group in ['pt5_inf','pt10_inf']:
        required(out/'artwork'/('v0_final_'+group+'.png'))
        for d in ['ratio','corrected_yields']:
            required(out/d/(group+'.png'))
    if inputs()!=checksums:raise ValueError('Inputs changed during the calculation')
    meta=dict(dataset='run3pp/calofitting',runs=50,radius=.4,mc_snapshot=tag,mc_tables=str(mc/'tables'),
              mc_factors_sha256=checksums[str(mc/'tables/factors.csv')],matched_summary_inputs=str(fit),inclusive_inputs=str(inc),
              reference='highest pT eligible jet with pT > 5 GeV/c, then |eta| <= 0.7, both PC overlap vetoes',
              V0_abs_eta_max_exclusive=1.1,truth_production_z_max_cm=10,reco_primary_vertex_z_max_cm=10,data_fits_version='eta07_z10 full R04',
              closure='Unvalidated diagnostic estimates',uncertainties='Independent signal fit errors only',
              started_utc=started,complete_utc=stamp(),input_sha256=checksums)
    (out/'inputs.json').write_text(json.dumps(meta,indent=2)+'\n')
    if target.exists():
        print('Recalculated and verified all four data tables against',target,'without overwriting existing results.')
    else:
        # GPFS publish lock for the sole writer of this result set.
        gate=target.parent/('.'+target.name+'.publish-lock')
        gate.mkdir()
        try:
            if os.path.lexists(target):
                raise FileExistsError(str(target))
            if out.stat().st_dev!=target.parent.stat().st_dev:
                raise OSError('Staging and destination are on different filesystems')
            os.rename(out,target)
        finally:
            gate.rmdir()
        print('Published verified data products in',target)
PY
