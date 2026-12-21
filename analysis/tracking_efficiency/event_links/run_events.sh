#!/usr/bin/env bash
# Single foreground process, always supervised.
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
project=$(cd "$src/../../.." && pwd)
if [[ $LFJET_EVENTS_GUARDED != yes ]]; then
 exec python3 "$project/MC/pp_sim_run28_condor/run_guarded.py" --timeout 1200 -- env LFJET_EVENTS_GUARDED=yes bash "$src/run_events.sh" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
ulimit -c 0
tag=preliminary_20261215
base=/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28
snap=$project/analysis/out/MC/$tag/eta11
out=$snap/tracking_efficiency/event_links
mode=$1
shift
case "$mode" in scan_events|scan_accepted) ;; *) exit 2;; esac
mkdir -p "$out"
cd "$out"
exec 9>"$mode.lock"
flock -n 9
c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" $(root-config --cflags) "$src/$mode.cc" $(root-config --libs) -o "$mode"
if [[ $# == 0 ]];then set -- Jet5GeV Jet12GeV Jet20GeV MB Jet8GeV; fi
for sample in "$@";do
 case "$sample" in MB|Jet5GeV|Jet12GeV|Jet20GeV|Jet8GeV) ;; *) exit 2;; esac
 dir=$mode.$sample
 if test -s "$dir/done"; then (cd "$dir" && sha256sum --quiet -c checksums); continue; fi
 target=$(mktemp -d "$out/.stage-$dir-XXXXXX")
 test ! -e "$dir"
 export LFJET_EVENT_SNAP="$snap"
 date -u +%FT%TZ
 ./"$mode" "$base" "$tag" "$target" "$sample" | tee "$target/progress.log"
 (cd "$target" && sha256sum "$src/$mode.cc" "$src/event_rows.h" *.csv > checksums && date -u +%FT%TZ > done)
 mv -T "$target" "$dir"
 date -u +%FT%TZ
done
