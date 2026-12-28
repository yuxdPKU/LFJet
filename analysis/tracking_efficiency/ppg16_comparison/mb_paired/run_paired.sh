#!/usr/bin/env bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
a=$(cd "$src/../../.." && pwd -P)
if [[ ${LFJET_MB_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout "${LFJET_MB_TIMEOUT:-1200}" -- env LFJET_MB_SUPERVISED=1 bash "$0" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
export TMPDIR=/tmp
export PYTHONDONTWRITEBYTECODE=1
o=$a/out/MC/run28_controls/MB_newtest_20261216
snap=${LFJET_RUN28_SNAPSHOT:?Set an explicit Run 28 eta11 directory for this historical check}
cd "$src"
case "${1:-status}" in
  prepare)
    mkdir -p "$o"
    python3 -Bu inventory_mb.py
    if [[ ! -e "$o/old_records.tsv" ]]; then bash old.sh; fi
    if [[ ! -e "$o/reduce" ]]; then
      c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" $(root-config --cflags) reduce.cc $(root-config --libs) -lcrypto -o "$o/reduce"
    fi
    python3 -Bu paired.py baseline
    python3 -Bu paired.py selftest ;;
  partial|full|status|cache|selftest|baseline)
    if [[ $# == 0 ]]; then set -- status; fi
    exec python3 -Bu paired.py "$@" ;;
  *) echo "Expected prepare, partial, cache, full, selftest or status" >&2;exit 2 ;;
esac
