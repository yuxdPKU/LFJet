#!/bin/bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
if [[ "${1:-}" != --guarded ]]; then
    exec python3 "$src/guard.py" 900 /bin/bash "$src/run_xi_v1.sh" --guarded
fi
cd "$src/.."
export X="$PWD/out/feed_down/releases/XiFeedDown_v1"
export M="${LF_MOMENTUM:-$PWD/out/embedding/momentum_20270101}"
dest=${LF_XI_OUTPUT:-${M}_Xi_v1}
[[ "$dest" = /* && ! -e "$dest" ]] || { echo 'Choose a fresh absolute LF_XI_OUTPUT' >&2; exit 1; }
umask 077
(cd "$X"; sha256sum -c SHA256SUMS >/dev/null)
export LF_FITS="${LF_FITS:-$PWD/out/data/run3pp_ana591_track50_20261227/run3pp/ratio}"
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${LF_RELEASE:-new}" >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d "$dest.tmp.XXXXXXXX")
echo "$work"
cd "$work"
python3 -Bu "$src/apply_xi_v1.py"
python3 -B "$src/plot_momentum.py" --xi-v1
gs -q -dBATCH -dNOPAUSE -dUseCropBox -sDEVICE=pdfwrite -sOutputFile=Momentum.pdf JC_momentum.pdf Kshort.pdf LambdaSum.pdf
gs -q -dBATCH -dNOPAUSE -sDEVICE=nullpage Momentum.pdf
cp "$src/XI_V1.md" README.md
mv -T "$work" "$dest"
