#!/usr/bin/env bash
# Run 29 is the active correction source. Keep the data selection checks in run29/reapply.sh.
set -eo pipefail
cd "$(dirname "$0")/.."
if [[ $# -eq 0 || "$1" == -* ]]; then set -- full_40000 "$@"; fi
exec python3 ../MC/pp_sim_run29_condor/run_guarded.py --timeout 2400 -- bash -c '
 source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null || exit 1
 source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null || exit 1
 exec bash run29/reapply.sh "$@"
' lfjet-apply "$@"
