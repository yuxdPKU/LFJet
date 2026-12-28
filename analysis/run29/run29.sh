#!/usr/bin/env bash
# CLI entrypoint for both shared-filesystem Condor workers and the submit host.
set -eo pipefail
root=/sphenix/user/xyu3/LFJet
src=$root/analysis/run29
if [[ $# == 0 ]]; then echo "run29.sh build | {advance,check,plan,match,analyze,data} {full_40000} [sample first 500]"; exit 2; fi
if [[ $1 != --worker ]]; then
 case $1 in
    build) limit=1500;; advance|check|plan) limit=180;; match) limit=14400;; analyze) limit=32000;; data) limit=1800;; *) exit 2;;
 esac
 exec python3 "$root/MC/pp_sim_run29_condor/run_guarded.py" --timeout "$limit" -- bash "$src/run29.sh" --worker "$@"
fi
shift
cd "$src"
ulimit -c 0
mode=$1
shift
if [[ $mode == advance || $mode == plan || $mode == check ]]; then
 exec python3 -B control.py "$mode" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
set -u
root=/sphenix/user/xyu3/LFJet
src=$root/analysis/run29
if [[ $mode == build ]]; then
 make -s -C mc -j2 check
 make -s -C mc -j2 -f Tools.mk
 exit 0
fi
tag=$1
shift
case $tag in full_40000) num=10000;; *) exit 2;; esac
base=/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29
out=$root/analysis/out/MC/run29/$tag/eta07_z10_20261226_59b481c9
cfg=$out/run29.tsv
bin=$src/mc/lfjet_mc
cd "$out"
if [[ $mode == match ]]; then sha256sum --quiet -c matcher.sha256; else sha256sum --quiet -c programs.sha256; fi
stamp() { printf '%s\t%s\n' "$(date -u +%FT%TZ)" "$1" >> timing.tsv; }
step() {
 local key=$1
 shift
 if [[ -s checks/"$key".done ]]; then return 0; fi
 stamp "$key"_start
 "$@"
 stamp "$key"_done
 date -u +%FT%TZ > checks/"$key".done
}
if [[ $mode == match ]]; then
 [[ $# == 3 && $1 =~ ^(MB|Jet10GeV|Jet12GeV|Jet20GeV)$ && $2 =~ ^(0|[1-9][0-9]*)$ && $3 == 500 ]]
 (( $2%500==0 && $2+500 <= num ))
 step "match_$1_$2" "$bin" match --root "$base" --snapshot "$tag" --sample "$1" --source merged --first "$2" --count "$3" --chunk "$3"
elif [[ $mode == analyze ]]; then
 step aggregate "$bin" from-match --root "$base" --snapshot "$tag" --work "$out" --daughter-pt 0 --config "$cfg"
 python3 -c 'import json,sys;x=json.load(open("tables/provenance.json"));assert x["input_events"]==int(sys.argv[1])*4000 and x["combined_label"]=="nominal",x' "$num"
 step axes "$src/mc/axes_plots" tables artwork
 step export "$bin" export --input-dir tables --output tables/corrections.root
 step mc_fits "$bin" fit --input tables/mass.csv --factors tables/factors.csv --output tables/fit_closure.csv
 step corrections_plots "$bin" figures --input-dir tables --output-dir "$out"
 step pvz_joint "$src/mc/pvz_counts" "$base" "$tag" tables "$cfg" "$tag"_eta07_z10
 step mc_panels "$src/mc/report_panels" mc tables artwork
 step closure_panels "$src/mc/control_panels" tables artwork
 step edge_response "$src/mc/edge_check" "$base" "$tag" tables "$cfg"
 step conditional_migration "$src/mc/conditional_migration" tables artwork/conditional
 test -s artwork/conditional/conditional_migration_summary.csv
 step matrices "$src/mc/compare_migration" tables artwork/migration_compare
 step mc_inclusive "$src/mc/inclusive_closure" "$base" "$tag" tables/bins.csv tables "$cfg"
 for d in geometric_acceptance tracking_efficiency selection_efficiency feed_down; do mkdir -p "$d"; cp "tables/$d.csv" "$d/"; done
 mkdir -p total_efficiency response closure
 cp tables/bins.csv tables/efficiency_axes.csv total_efficiency/
 cp tables/response.csv tables/joint_response.csv response/
 cp tables/closure.csv tables/fit_closure.csv tables/inclusive*csv closure/
 for f in tables/corrections.root tables/inclusive_fit_closure.csv artwork/response_pt5_inf.png artwork/response_pt10_inf.png; do test -s "$f"; done
 stamp analysis_done
 date -u +%FT%TZ > analysis_complete_utc.txt
elif [[ $mode == data ]]; then
 test -s analysis_complete_utc.txt
 step data bash "$src/reapply.sh" "$tag"
else exit 2
fi
