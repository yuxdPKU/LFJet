#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")" || exit 1
src="$PWD"
analysis="$(cd .. && pwd -P)"
guard="$analysis/../MC/pp_sim_run28_condor/run_guarded.py"
if [ "${LFJET_LEAD_SCAN_GUARDED:-0}" != 1 ]; then
  exec python3 "$guard" --timeout 8400 -- env LFJET_LEAD_SCAN_GUARDED=1 bash "$src/scan_inputs.sh" "$@"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
out="$analysis/out/MC/run29_leading"
case "${1:?all or eta07}" in
 all) ext= ;;
 eta07) ext=07 ; out="$out/eta07" ;;
 *) exit 2 ;;
esac
mkdir -p "$out"
cd "$out"
exec 9>".scan.lock"
flock -n 9 || exit 1
g++ -O2 -std=c++17 -isystem "$OFFLINE_MAIN/include" "$src/scan$ext.cc" -o "scan.$$" -L"$OFFLINE_MAIN/lib" -Wl,--no-as-needed -ljetbase -ljetbase_io -lphhepmc_io -lphhepmc -lffaobjects -lphool $(root-config --cflags --libs)
mv "scan.$$" scan
python3 -Bu "$src/collect$ext.py"
