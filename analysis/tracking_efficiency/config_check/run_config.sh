#!/usr/bin/env bash
set -euo pipefail
base=/sphenix/user/xyu3/LFJet
src=$base/analysis/tracking_efficiency/config_check
guard=$base/MC/pp_sim_run28_condor/run_guarded.py
[[ $# == 3 && $1 =~ ^[[:alnum:]_]+$ ]] || exit 2
case "$2" in
 old|new) exec python3 "$guard" --timeout 8000 -- python3 -u "$src/run_config.py" "$1" "$2" "$3" ;;
 compare) [[ $3 == 210 ]]; exec python3 "$guard" --timeout 300 -- python3 -u "$src/extract.py" "$1" full ;;
 plot) [[ $3 =~ ^review_[[:digit:]]+_[[:digit:]]+$ ]]; exec python3 "$guard" --timeout 120 -- bash "$src/plot.sh" "$base/analysis/out/MC/run28_controls/$1/$3" ;;
 *) exit 2;;
esac
