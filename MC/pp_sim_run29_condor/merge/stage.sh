#!/bin/bash
set -eo pipefail
ulimit -c 0
here=/sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor/merge
if [[ $1 != inner ]]; then
 exec python3 /sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor/run_guarded.py --timeout 30000 -- bash "$here/stage.sh" inner "$@"
fi
shift
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null
source /opt/sphenix/core/bin/setup_local.sh /sphenix/u/xyu3/install >/dev/null
cd "$here"
exec python3 -B stage.py "$@"
