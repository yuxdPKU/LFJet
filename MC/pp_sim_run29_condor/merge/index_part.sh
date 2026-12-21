#!/usr/bin/env bash
set -eo pipefail
ctrl=/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor
exec python3 "$ctrl/run_guarded.py" --timeout 21000 -- python3 -Bu "$ctrl/merge/index_part.py" "$1" "$2"
