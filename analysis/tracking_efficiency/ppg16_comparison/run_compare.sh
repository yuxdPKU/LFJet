#!/usr/bin/env bash
set -eo pipefail
a=$(cd "$(dirname "$0")"/../.. && pwd -P)
if [[ ${LFJET_COMPARISON_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 2400 -- env LFJET_COMPARISON_SUPERVISED=1 bash "$0" "$@"
fi
export TMPDIR=${TMPDIR:-/tmp}
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
ulimit -c 0
src=$a/tracking_efficiency/ppg16_comparison
snap=${LFJET_RUN28_SNAPSHOT:?Set an explicit Run 28 eta11 directory for this historical check}
base=/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/MB/merge/final_20261215
out=$a/out/MC/run28_controls/ppg16_comparison_20261216
mkdir -p "$out"
cd "$out"
mkdir .active
trap 'rmdir .active' EXIT
test ! -e mb.csv
c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" $(root-config --cflags) "$src/compare.cc" $(root-config --libs) -o compare_mb
echo "Run 28 minimum bias, 20000 segments"
date -u +%FT%TZ
./compare_mb "$base" 20000 "part.$$.csv" | tee "scan.$$.log"
mv "part.$$.csv" mb.csv
sha256sum "$src/compare.cc" "$snap/source/mc/analysis.h" mb.csv > scan.sha256
date -u +%FT%TZ

