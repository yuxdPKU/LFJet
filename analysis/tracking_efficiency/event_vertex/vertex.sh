#!/usr/bin/env bash
set -eo pipefail
a=/sphenix/user/xyu3/LFJet/analysis
src="$a/tracking_efficiency/event_vertex"
tag=preliminary_20261215
f="$a/out/MC/$tag/eta11"
o="$f/tracking_efficiency/diagnostics/event_vertex"
if [[ ${LFTRACK_SUPERVISED:-0} != 1 ]]; then
  exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 2400 -- env LFTRACK_SUPERVISED=1 bash "$0" "$@"
fi
mkdir -p "$o"/{bin,log}
cd "$o"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
ulimit -c 0
exe="bin/scan_vertex.$(hostname -s).$$"
c++ -O2 -Wall -Wextra -std=c++17 -I"$f/source" $(root-config --cflags) "$src/scan_vertex.cc" $(root-config --libs) -o "$exe"
for s in "$@"; do
 case $s in MB|Jet5GeV|Jet12GeV|Jet20GeV|Jet8GeV) ;; *) exit 2;; esac
 guard=".$s.scan_lock"
 if ! mkdir "$guard"; then echo "$s locked by another vertex scan, refusing a duplicate" >&2; exit 1; fi
 trap 'rmdir "$guard"' EXIT
 if [[ -f $s/complete.txt ]]; then
   (cd "$s" && sha256sum --quiet -c hashes.txt)
 else
   step=."$s".$(hostname -s).$$
   test ! -e "$s"
   "$exe" /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28 "$tag" "$s" "$f/tables/weights.csv" "$step" | tee "log/$s.log"
   (cd "$step" && sha256sum "$src/scan_vertex.cc" "$src/../pair_diagnostics.h" vertex_counts.csv complete.txt "$f/tables/weights.csv" >hashes.txt)
   mv -T "$step" "$s"
 fi
 rmdir "$guard"
 trap - EXIT
 done
