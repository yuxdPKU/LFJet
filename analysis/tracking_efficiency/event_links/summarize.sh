#!/usr/bin/env bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
project=$(cd "$src/../../.." && pwd)
if [[ $LFJET_EVENTS_GUARDED != yes ]]; then
 exec python3 "$project/MC/pp_sim_run28_condor/run_guarded.py" --timeout 240 -- env LFJET_EVENTS_GUARDED=yes bash "$src/summarize.sh"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
ulimit -c 0
snap=$project/analysis/out/MC/preliminary_20261215/eta11
out=$snap/tracking_efficiency/event_links
cd "$out"
exec 9>summary.lock
flock -n 9
for kind in scan_events scan_accepted; do
 for sample in MB Jet5GeV Jet12GeV Jet20GeV Jet8GeV; do
   (cd "$kind.$sample" && sha256sum --quiet -c checksums)
 done
done
c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" $(root-config --cflags) "$src/summarize_events.cc" $(root-config --libs) -o summarize_events
stage=$(mktemp -d "$out/.summary-XXXXXX")
./summarize_events "$out" "$stage" "$snap" | tee "$stage/validation.log"
(cd "$stage" && sha256sum "$src/summarize_events.cc" "$src/summarize.sh" *.csv "$snap/tracking_efficiency/diagnostics/pair_summary.csv" > checksums && date -u +%FT%TZ > done)
if test -d summary; then
 cmp "$stage/event_periodicity.csv" summary/event_periodicity.csv
 cmp "$stage/companion_summary.csv" summary/companion_summary.csv
 cmp "$stage/segment_check.csv" summary/segment_check.csv
 mv -T "$stage" "recheck.$(date -u +%s)"
else
 mv -T "$stage" summary
fi
