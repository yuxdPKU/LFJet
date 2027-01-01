#!/bin/bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
if [[ "${1:-}" != --guarded ]]; then
    exec python3 "$src/guard.py" 900 /bin/bash "$src/run.sh" --guarded
fi
umask 077
source /opt/sphenix/core/bin/sphenix_setup.sh -n "${LF_RELEASE:-new}" >/dev/null
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export LF_BLOCKS="${LF_BLOCKS:-/sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/blocks.csv.gz}"
export LF_FITS="${LF_FITS:-$src/../out/data/run3pp_ana591_track50_20261227/run3pp/ratio}"
out="${LF_OUTPUT:-$src/../out/embedding/jet_pt_20270101}"
mkdir -p "$(dirname "$out")"
if [[ -e "$out" ]]; then echo "Output already exists. Set LF_OUTPUT to a fresh path." >&2; exit 1; fi
work=$(mktemp -d "$out.tmp.XXXXXXXX")
echo "Building in $work"
(
    cd "$work"
    python3 -B "$src/calculate.py"
    python3 -B "$src/plot.py"
    pages=(14_tracking 15_silicon_selection 16_total 17_precision 18_precision_by_jet)
    for name in "${pages[@]}" contrast; do
        test -s "$name.png"
        gs -q -dBATCH -dNOPAUSE -dUseCropBox -sDEVICE=pdfwrite -sOutputFile=trim.pdf "$name.pdf"
        mv trim.pdf "$name.pdf"
    done
    gs -q -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -sOutputFile=JetPt.pdf "${pages[@]/%/.pdf}"
    gs -q -dBATCH -dNOPAUSE -sDEVICE=nullpage JetPt.pdf contrast.pdf
    python3 -B "$src/check.py"
    sha256sum "$src"/*.py "$src"/run.sh > code.sha256
)
mv -T "$work" "$out"
echo "Validated $out"
