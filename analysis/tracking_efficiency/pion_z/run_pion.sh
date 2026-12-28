#!/usr/bin/env bash
set -eo pipefail
a=/sphenix/user/xyu3/LFJet/analysis
if [[ ${LFJET_PION_GUARDED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 2400 -- env LFJET_PION_GUARDED=1 bash "$0" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
ulimit -c 0
src=$a/tracking_efficiency/pion_z
snap=${LFJET_RUN28_SNAPSHOT:?Set an explicit Run 28 eta11 directory for this historical check}
q=$snap/tracking_efficiency/pion_z
cd "$q"
mkdir .combine.lock
trap 'rmdir .combine.lock' EXIT
if [[ ! -s pion_vertex.csv ]]; then
 for s in Jet5GeV Jet8GeV Jet12GeV Jet20GeV MB;do
  if [[ ! -s "$s.csv" ]];then
    c++ -std=c++17 -O2 -I"$snap/source" $(root-config --cflags) "$src/pion_z.cc" $(root-config --libs) -o "pion_z.$s"
    "./pion_z.$s" "$snap/tables/weights.csv" "$s" /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28 ".$s.csv.tmp"
    mv ".$s.csv.tmp" "$s.csv"
  fi
 done
 c++ -std=c++17 -O2 -I"$snap/source" $(root-config --cflags) "$src/pion_combine.cc" $(root-config --libs) -o pion_combine
 ./pion_combine "$snap" | tee validation.log
 sha256sum "$src/pion_z.cc" "$src/pion_combine.cc" "$snap/tables/weights.csv" *.csv > verified.sha256
fi
sha256sum --quiet -c verified.sha256

