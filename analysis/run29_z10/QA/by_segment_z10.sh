#!/usr/bin/env bash
set -eo pipefail
ctrl=/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor
exec python3 "$ctrl/run_guarded.py" --timeout 5400 -- bash -c '
set -eo pipefail
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
ulimit -c 0
out=/sphenix/user/xyu3/LFJet/analysis/out/MC/run29/full_40000/eta07_z10/validation
cd "$out"
dest="$1_$2.csv"
if [[ -s $dest ]]; then exit 0; fi
tmp=$(mktemp "$dest.XXXXXXXX")
trap "unlink $tmp" EXIT
./by_segment_z10 /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29 "$1" "$2" "$tmp"
test "$(wc -l <"$tmp")" = 75001
ln "$tmp" "$dest"
' audit "$1" "$2"
