#!/usr/bin/env bash
# Read-only diagnostic. Keep all result files separate from the input production.
set -eu
dir=$(cd "$(dirname "$0")" && pwd)
exec python3 "$dir/../../../MC/pp_sim_run28_condor/run_guarded.py" --timeout 2400 -- python3 "$dir/replay.py" "$@"
