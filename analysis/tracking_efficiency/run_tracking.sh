#!/usr/bin/env bash
# Run from LFJet/analysis. Frozen snapshots are read-only inputs.
set -eo pipefail
base=$(cd "$(dirname "$0")"/.. && pwd)
if [[ ${LFTRACK_SUPERVISED:-0} != 1 ]]; then
  exec python3 "$base/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 3600 -- env LFTRACK_SUPERVISED=1 bash "$base/tracking_efficiency/run_tracking.sh" "$@"
fi
mode=${1:-all}
tag=${2:-preliminary_20261215}
[[ "$tag" =~ ^preliminary_[0-9]{8}$ ]] || exit 2
[[ "$mode" =~ ^(all|scan|pilot|combine|plot|MB|Jet5GeV|Jet8GeV|Jet12GeV|Jet20GeV)$ ]] || exit 2
src=$base/tracking_efficiency
snap=$base/out/MC/$tag/eta11
io=/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28
dest=$snap/tracking_efficiency/diagnostics
frozen=$snap/source
weights=$snap/tables/weights.csv
test -s "$snap/analysis_complete_utc.txt"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
ulimit -c 0
mkdir -p "$dest"/{bin,log,parts}
cd "$dest"
exec 8>".run.$mode.lock"
flock -n 8
compile(){
  local prog=$1
  c++ -O2 -Wall -Wextra -std=c++17 -I"$frozen" $(root-config --cflags) "$src/$prog.cc" $(root-config --libs) -o "bin/$prog.$mode.tmp"
  mv "bin/$prog.$mode.tmp" "bin/$prog.$mode"
}
run_sample(){
  local s=$1
  exec 7>".sample.$s.lock"
  flock -n 7
  if [[ -s "parts/$s/complete.txt" ]]; then
    (cd "parts/$s" && sha256sum --quiet -c inputs.sha256)
    echo "Verified existing $s"; exec 7>&-; return
  fi
  local stage="parts/.$s.$$"
  test ! -e "parts/$s"
  date -u +%FT%TZ
  "bin/scan_tracking.$mode" "$io" "$tag" "$s" "$weights" "$stage" | tee -a "log/$s.log"
  sha256sum "$src/scan_tracking.cc" "$src/pair_diagnostics.h" "$weights" "$frozen/mc/analysis.h" "$frozen/tracking_efficiency/matching.h" > "$stage/inputs.sha256"
  (cd "$stage" && sha256sum diagnostics.csv pt_radius.csv complete.txt >> inputs.sha256)
  mv -T "$stage" "parts/$s"
  exec 7>&-
  date -u +%FT%TZ
}
if [[ $mode != combine && $mode != plot ]]; then
  compile scan_tracking
  case $mode in
    pilot) "bin/scan_tracking.$mode" "$io" "$tag" Jet5GeV "$weights" "pilot.$$" --first-block; exit ;;
    scan|all) for s in Jet5GeV Jet12GeV Jet20GeV MB Jet8GeV; do run_sample "$s"; done ;;
    *) run_sample "$mode"; exit ;;
  esac
  [[ $mode == all ]] || exit 0
fi
exec 9>".publish.lock"
flock -n 9
if [[ $mode != plot ]]; then
  compile test_tracking
  "bin/test_tracking.$mode"
  compile combine_tracking
  compile tracking_summary
  c++ -std=c++17 -O2 -Wall -Wextra "$src/verify_tracking.cc" -o "bin/verify_tracking.$mode"
  for s in Jet5GeV Jet12GeV Jet20GeV MB Jet8GeV; do (cd "parts/$s" && sha256sum --quiet -c inputs.sha256); done
  stage=".tables.$$"
  mkdir "$stage"
  "bin/combine_tracking.$mode" "$tag" "$weights" parts "$stage"
  "bin/verify_tracking.$mode" "$stage/diagnostics.csv" "$snap/tables/bins.csv" | tee "$stage/verification.log"
  "bin/tracking_summary.$mode" "$stage"
  for file in diagnostics.csv pt_radius.csv verification.log pair_summary.csv lambda_low_pt.csv kinematics.csv; do mv "$stage/$file" "$file"; done
  rmdir "$stage"
  sha256sum diagnostics.csv pt_radius.csv pair_summary.csv lambda_low_pt.csv kinematics.csv "$snap/tables/bins.csv" "$weights" > verified.sha256
fi
sha256sum --quiet -c verified.sha256
compile plot_tracking_batch
"bin/plot_tracking_batch.$mode" "$dest" >log/plot.log 2>&1
sha256sum "$src"/*.cc "$src"/*.h "$src"/plot_tracking_diagnostics.C "$src"/run_tracking.sh > code.sha256
date -u +%FT%TZ > complete_utc.txt
echo "Run 28 tracking diagnostics verified in $dest"
