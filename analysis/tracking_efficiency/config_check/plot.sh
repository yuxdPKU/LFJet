#!/usr/bin/env bash
set -eo pipefail
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5 >/dev/null
dir=$1
src=/sphenix/user/xyu3/LFJet/analysis/tracking_efficiency/config_check
test -s "$dir/csv/event_summary.csv" && test ! -e "$dir/track_z.root"
c++ -std=c++17 -O2 -Wall -Wextra $(root-config --cflags) "$src/plot_track_z.cc" $(root-config --libs) -o "$dir/plot_z"
"$dir/plot_z" "$dir"
