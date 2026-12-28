#!/usr/bin/env bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
a=$(cd "$src"/../.. && pwd -P)
if [[ ${LFJET_COMPARISON_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 300 -- env LFJET_COMPARISON_SUPERVISED=1 bash "$0"
fi
export TMPDIR=/tmp
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
snap=${LFJET_RUN28_SNAPSHOT:?Set an explicit Run 28 eta11 directory for this historical check}
out=$a/out/MC/run28_controls/ppg16_comparison_20261216
cd "$out"
sha256sum --quiet -c scan.sha256
c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" "$src/summarize.cc" -o summarize
./summarize mb.csv "$src/table3.csv" "$snap/tables" | tee validation.log
sha256sum lfjet_validation.csv table3_side_by_side.csv "$src/table3.csv" "$src/summarize.cc" >checked.sha256
