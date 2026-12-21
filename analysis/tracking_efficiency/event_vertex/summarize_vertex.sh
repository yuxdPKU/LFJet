#!/usr/bin/env bash
set -eo pipefail
a=/sphenix/user/xyu3/LFJet/analysis
if [[ ${LFTRACK_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 300 -- env LFTRACK_SUPERVISED=1 bash "$0"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
s=$a/out/MC/preliminary_20261215/eta11
t=$a/tracking_efficiency/event_vertex
cd "$s/tracking_efficiency/diagnostics/event_vertex"
for name in MB Jet5GeV Jet8GeV Jet12GeV Jet20GeV; do (cd "$name" && sha256sum --quiet -c hashes.txt); done
c++ -std=c++17 -O2 -Wall -Wextra -I"$s/source" "$t/vertex_summary.cc" -o bin/vertex_summary
bin/vertex_summary "$s" | tee checks.log
