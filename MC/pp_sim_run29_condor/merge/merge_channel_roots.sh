#!/usr/bin/env bash
set -eo pipefail
ctrl=/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor
if [[ $# != 3 ]]; then exit 2; fi
case "$1" in MB|Jet10GeV|Jet12GeV|Jet20GeV) ;; *) exit 2;; esac
case "$3" in wave1_20000|full_40000) ;; *) exit 2;; esac
case "$2" in vertex_qa|mctruth|jet_reco|pipi_reco|ppi_reco|mc_track_match|pipi_likesign_reco|ppi_likesign_reco) ;; *) exit 2;; esac
exec python3 "$ctrl/run_guarded.py" --timeout 38000 -- bash -c '
 source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null || exit 1
 source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null || exit 1
 exec /sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor/merge/run29_merge "/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29/$1" "$2" "$3"
' lfjet-merge "$1" "$2" "$3"

