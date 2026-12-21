#!/usr/bin/env bash
set -eo pipefail
s=$(cd "$(dirname "$0")" && pwd)
if [[ ${LFJET_FINAL_TRACKING_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$s/../../MC/pp_sim_run28_condor/run_guarded.py" --timeout "${LFJET_FINAL_TTL:-10800}" -- env LFJET_FINAL_TRACKING_SUPERVISED=1 bash "$s/run_final_tracking.sh" "$@"
fi
case ${1:-} in
  control|packet|verify) ;;
  prepare|scan|combine|all)
   source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
   source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null ;;
  *) echo "Usage: bash run_final_tracking.sh control|prepare|scan SAMPLE ...|combine|verify|packet|all" >&2; exit 2;;
esac
ulimit -c 0
exec python3 -B -u "$s/final_tracking.py" "$@"

