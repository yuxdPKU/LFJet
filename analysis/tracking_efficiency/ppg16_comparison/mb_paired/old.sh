#!/usr/bin/env bash
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
a=$(cd "$src/../../.." && pwd -P)
if [[ ${LFJET_MB_SUPERVISED:-0} != 1 ]]; then
 exec python3 "$a/../MC/pp_sim_run28_condor/run_guarded.py" --timeout 1800 -- env LFJET_MB_SUPERVISED=1 bash "$0"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -u
export TMPDIR=/tmp
o=$a/out/MC/run28_controls/MB_newtest_20261216
snap=${LFJET_RUN28_SNAPSHOT:?Set an explicit Run 28 eta11 directory for this historical check}
mb=/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/MB
cd "$o"
mkdir .baseline
trap 'rmdir .baseline' EXIT
test -s old.tsv
test ! -e old_records.tsv
c++ -O2 -Wall -Wextra -std=c++17 -I"$snap/source" $(root-config --cflags) "$src/scan_paired.cc" $(root-config --libs) -lcrypto -o scan_paired
date -u +%FT%TZ
./scan_paired merged "$mb" old.tsv "old.$$.partial" | tee -a old_scan.log
awk 'NR==1 || NR==2 || NR==50 || NR==190 || NR==3334 || NR==8500 || NR==10000' old.tsv > control.tsv
./scan_paired flat "$mb" control.tsv "flat.$$.partial"
awk 'NR==1 || NR==2 || NR==50 || NR==190 || NR==3334 || NR==8500 || NR==10000' "old.$$.partial" > check.tsv
cmp "flat.$$.partial" check.tsv
mv "old.$$.partial" old_records.tsv
mv "flat.$$.partial" old_flat_control.tsv
sha256sum old.tsv old_records.tsv old_flat_control.tsv "$src/scan_paired.cc" "$src/base.h" scan_paired > old.sha256
date -u +%FT%TZ

