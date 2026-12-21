#!/usr/bin/env bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
a=$(cd "$src"/../.. && pwd -P)
if [[ ${LFJET_COMPARISON_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 180 -- env LFJET_COMPARISON_SUPERVISED=1 bash "$0"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
out=$a/out/MC/run28_controls/ppg16_comparison_20261216
cd "$out"
sha256sum --quiet -c checked.sha256
g++ -O2 $(root-config --cflags) "$src/plot_table3.cc" $(root-config --libs) -o plot_table3
./plot_table3
