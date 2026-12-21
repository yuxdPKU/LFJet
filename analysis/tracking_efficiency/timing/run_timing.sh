#!/usr/bin/env bash
# Compare just one configurable change at a time. No Condor jobs.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
base=/sphenix/user/xyu3/LFJet
tag=${1:-}
events=${2:-16}
arm=${3:-nominal}
[[ $tag =~ ^[a-zA-Z][[:alnum:]_-]*$ && $events =~ ^[1-9][0-9]*$ && $events -le 100 ]] || exit 2
[[ $arm =~ ^(nominal|finder|sampa|nonstream)$ ]] || exit 2
exec python3 "$base/MC/pp_sim_run28_condor/run_guarded.py" --timeout 2400 -- python3 -u "$here/arm.py" "$tag" "$events" "$arm"
