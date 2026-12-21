#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")" || exit 1
src="$PWD"
analysis="$(cd .. && pwd -P)"
guard="$analysis/../MC/pp_sim_run28_condor/run_guarded.py"
if [ "${LFJET_LEAD_QA_GUARDED:-0}" != 1 ]; then
  exec python3 "$guard" --timeout 600 -- env LFJET_LEAD_QA_GUARDED=1 bash "$src/qa.sh" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
axis=${1:?all or eta07}
phase=${2:?wave1 or full}
case "$phase" in wave1) n=5000 ;; full) n=10000 ;; *) exit 2;; esac
out="$analysis/out/MC/run29_leading"
case "$axis" in
  all) extension= ;;
  eta07) extension=07 ; out="$out/eta07" ;;
  *) exit 2 ;;
esac
python3 -B "$src/assemble$extension.py" "$phase"
cd "$out/$phase"
sha256sum --quiet -c checked.sha256
dir=$(mktemp -d "$out/.inspect-XXXXXXXX")
finish_lead_qa() {
  for own in plot overlap sample_counts.csv spectrum.csv leading_truth_overlay.png leading_truth_overlay.root leading_truth_overlay.pdf overlap.csv plot.sha256; do
    if [ -f "$dir/$own" ]; then unlink "$dir/$own"; fi
  done
  rmdir "$dir"
}
trap finish_lead_qa EXIT
cd "$dir"
c++ -std=c++17 -O2 "$src/plot$extension.cc" $(root-config --cflags --libs) -o plot
c++ -std=c++17 -O2 "$src/overlap.cc" -o overlap
./plot "$out/$phase/manifest.list" "$n"
./overlap "$out/$phase/manifest.list" "$n" overlap.csv
sha256sum leading_truth_overlay.{root,pdf,png} sample_counts.csv spectrum.csv overlap.csv > plot.sha256
sha256sum --quiet -c plot.sha256
mv leading_truth_overlay.{root,pdf,png} sample_counts.csv spectrum.csv overlap.csv plot.sha256 "$out/$phase"
cd "$out/$phase"
sha256sum --quiet -c plot.sha256
cat sample_counts.csv overlap.csv
