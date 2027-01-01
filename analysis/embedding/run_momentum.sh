#!/bin/bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
if [[ "${1:-}" != --guarded ]]; then
    exec python3 "$src/guard.py" 3600 /bin/bash "$src/run_momentum.sh" --guarded
fi
umask 077
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${LF_RELEASE:-new}" >/dev/null
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export LF_ROOTS="${LF_ROOTS:-/sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/root}"
export LF_FITS="${LF_FITS:-$src/../out/data/run3pp_ana591_track50_20261227/run3pp/ratio}"
export G="$src"
cd "$src/../out/embedding"
test -s jet_pt_root_20270101/efficiencies.root
out=$(mktemp -d momentum_replay.XXXXXXXX)
echo "$PWD/$out"
cd "$out"
python3 -Bu "$src/pack_response.py"
python3 -Bu "$src/response_draws.py"
python3 -Bu "$src/solve_response.py"
python3 -B "$G/plot_momentum.py";gs -q -dBATCH -dNOPAUSE -dUseCropBox -sDEVICE=pdfwrite -sOutputFile=Momentum.pdf JC_momentum.pdf Kshort.pdf LambdaSum.pdf;tar -czf results.tar.gz *.csv *.json momentum.root *.png Momentum.pdf
