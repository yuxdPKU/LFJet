#!/usr/bin/env bash
# Plot a matched 210-event Jet20 control. Keep previously published outputs.
set -eo pipefail
src=/sphenix/user/xyu3/LFJet/analysis/tracking_efficiency/config_check
out=/sphenix/user/xyu3/LFJet/analysis/out/MC/run28_controls/jet20_seg0_20261216a/review_210_1797354545039676460
if [[ ${LFJET_Z_SUPERVISED:-0} != 1 ]]; then
  exec python3 /sphenix/user/xyu3/LFJet/MC/pp_sim_run28_condor/run_guarded.py --timeout 180 -- env LFJET_Z_SUPERVISED=1 bash "$src/plot_signed.sh"
fi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
set -eu
ulimit -c 0
test -s "$out/csv/paired_events.csv"
test -s "$out/csv/track_absz_5cm.csv"
work=$(mktemp -d "$out/.track_z_signed.XXXXXXXXXX")
cleanup_stage() {
  rm -f -- "$work/plot" "$work/track_z_signed.root" "$work/track_z_signed.pdf" "$work/track_z_signed.png" "$work/track_z_signed_5cm.csv"
  rmdir "$work"
}
trap cleanup_stage EXIT
export TMPDIR="$work"
c++ -std=c++17 -O2 -Wall -Wextra $(root-config --cflags) "$src/plot_track_z_signed.cc" $(root-config --libs) -o "$work/plot"
targets=(csv/track_z_signed_5cm.csv track_z_signed.pdf track_z_signed.png track_z_signed.root)
existing=0
for name in "${targets[@]}";do
  dst="$out/$name"
  if [[ -e "$dst" || -L "$dst" ]]; then
    [[ -s "$dst" && -f "$dst" && ! -L "$dst" ]]
    existing=$((existing+1))
  fi
done
if [[ $existing == 4 ]];then
  ln "$out/track_z_signed.root" "$work/track_z_signed.root"
  "$work/plot" "$out" "$work" --verify
  cmp "$out/csv/track_z_signed_5cm.csv" "$work/track_z_signed_5cm.csv"
  echo 'Verified previous signed track-z files.'
  exit 0
elif [[ $existing != 0 ]]; then
  echo 'A partial set of signed track-z outputs exists. No files changed.' >&2
  exit 1
fi
"$work/plot" "$out" "$work"
# Check the signed counts against the existing |z| control for exactly the
# same 210 paired events. None of their tracks lies exactly on a bin edge.
python3 - "$work/track_z_signed_5cm.csv" "$out/csv/track_absz_5cm.csv" <<'PY'
import sys,csv
def counts(f):
    with open(f) as stream:
        rows=list(csv.DictReader(stream))
    return {(a["arm"],int(a["lo_cm"])):(int(a["n_tracks"]),int(a["n_si"])) for a in rows}
zs,za=map(counts,sys.argv[1:])
if len(zs)!=96 or len(za)!=48:raise RuntimeError("Incomplete z table")
for (arm,lo),expected in za.items():
    got=tuple(x+y for x,y in zip(zs[arm,lo],zs[arm,-lo-5]))
    if got!=expected:raise RuntimeError((arm,lo,got,expected))
print("All signed z bins fold to the original absolute z counts.")
PY
for name in "${targets[@]}"; do
  test -s "$work/${name##*/}"
  ln "$work/${name##*/}" "$out/$name"
done

