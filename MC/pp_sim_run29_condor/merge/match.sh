#!/bin/bash
set -eo pipefail
ulimit -c 0
here=/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor/merge
if [[ $1 != inner ]]; then
 exec python3 /sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor/run_guarded.py --timeout 14400 -- bash "$here/match.sh" inner "$@"
fi
shift
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
cd "$here"
sha256sum --quiet -c matcher.sha256
exec ./source/mc/lfjet_mc match --root /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29 --snapshot full_40000 --sample "$1" --source merged --first "$2" --count 500 --chunk 500
