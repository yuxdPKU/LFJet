#!/bin/bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
if [[ "${1:-}" != --guarded ]]; then
    exec python3 "$src/../guard.py" 3600 /bin/bash "$src/run.sh" --guarded "$@"
fi
shift
umask 077
export G=$(dirname "$src")
export LF_ROOTS="${LF_ROOTS:-/sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/root}"
export LF_FITS="${LF_FITS:-$G/../out/data/run3pp_ana591_track50_20261227/run3pp/ratio}"
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${LF_RELEASE:-new}" >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "${1:?Supply the directory of the nominal momentum results}"
test -s ratios.csv && test -s responses.csv || exit 1
work=$(mktemp -d "$PWD/guard_check.XXXXXXXX")
echo "$work"
cd "$work"
cp "${LF_JOINT:-$G/../out/closure_cone_20270101/joint_JC.csv}" joint_JC.csv
if [[ -n "${LF_GUARD_INPUTS:-}" ]]; then
    cp "$LF_GUARD_INPUTS"/{k,b,upperrow}.csv .
else
    python3 -B "$src/scan_guard.py"
    python3 -B "$src/upperrow.py"
fi
python3 -B "$src/fit_tail.py"
python3 -B "$src/fixshape.py"
python3 -B "$src/uncertainty.py"
