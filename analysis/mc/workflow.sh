#!/usr/bin/env bash
# From LFJet/analysis. All paths supplied by the caller are relative to analysis/.
set -eo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
mode=${1:-help}
if [[ $mode == apply ]]; then shift; exec bash mc/reapply.sh "$@"; fi
work=${2:-out/pp_sim_run28}
tables="$work/tables"
if [[ $mode == help ]]; then
    echo "Usage: bash mc/workflow.sh {check|preview|full|prepare|shard|merge|match|from-match|match-preview|apply} [work_dir] [options]"
    echo "For a frozen snapshot, use bash mc/workflow.sh apply full_40000."
    echo "For shard, append index and total. For apply, append --br-ks ... --br-lambda ... and optional --jet-group all."
    exit 0
fi
if [[ ${LFJET_GUARDED:-0} != 1 ]]; then
    exec python3 ../MC/pp_sim_run28_condor/run_guarded.py --timeout "${LFJET_TIMEOUT:-21600}" -- \
        env LFJET_GUARDED=1 bash mc/workflow.sh "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 > /dev/null || exit 1
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install > /dev/null || exit 1
set -eu
case "$mode" in
    check)
        make -s -C mc check
        exit ;;
    preview|full|prepare)
        make -s -C mc lfjet_mc
        extra=()
        if [[ $mode == preview ]]; then extra+=(--partial); fi
        mc/lfjet_mc manifest --out "$work/segments.tsv" --check-sizes "${extra[@]}"
        if [[ ! -s "$work/segments.tsv" ]]; then echo 'No completed segments yet.'; exit 0; fi
        if [[ $mode == prepare ]]; then exit 0; fi
        mc/lfjet_mc run --manifest "$work/segments.tsv" --work "$work" ;;
    shard)
        mc/lfjet_mc run --manifest "$work/segments.tsv" --work "$work" --shard "${3:?shard number}" --shards "${4:?number of shards}"
        exit ;;
    merge)
        mc/lfjet_mc run --manifest "$work/segments.tsv" --work "$work" --merge-only ;;
    match)
        sample=${2:?specify a sample}
        shift 2
        make -s -C mc lfjet_mc
        mc/lfjet_mc match --sample "$sample" "$@"
        exit ;;
    from-match|match-preview)
        shift 2
        make -s -C mc lfjet_mc
        extra=()
        if [[ $mode == match-preview ]]; then extra+=(--partial); fi
        mc/lfjet_mc from-match --work "$work" "${extra[@]}" "$@" ;;

    *) echo "Unknown mode $mode" >&2; exit 2 ;;
esac
mc/lfjet_mc export --input-dir "$tables" --output "$tables/corrections.root"
mc/lfjet_mc plot --input-dir "$tables" --output-dir "$tables/plots"
if [[ $mode != preview && $mode != match-preview ]]; then
    mc/lfjet_mc fit --input "$tables/mass.csv" --factors "$tables/factors.csv" --output "$tables/fit_closure.csv"
fi
