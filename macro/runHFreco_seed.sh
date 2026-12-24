#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 || exit 2
[[ "${OFFLINE_MAIN##*/}" == ana.591 ]] || exit 2
echo "$OFFLINE_MAIN"

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

# uncomment for local development
#export SPHENIX=${HOME}/sPHENIX
#export MYINSTALL=$SPHENIX/install
export MYINSTALL=${HOME}/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH
export PATH="$HOME/.local/bin:$PATH"

source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

if (( $# != 6 && $# != 7 )); then
  echo "Usage: $0 EVENTS SEED OUTDIR USE_JETCALO USE_CALOFITTING [DO_VERTEX_QA] SKIP" >&2
  exit 2
fi

nEvents=$1
seedInput=$2
outDir=$3
use_jetcalo=$4
use_calofitting=$5
if (( $# == 7 )); then
  doVertexQA=$6
  nSkip=$7
else
  doVertexQA=true
  nSkip=$6
fi
case "$doVertexQA" in
  true|false|0|1) ;;
  *) echo "Invalid DO_VERTEX_QA: $doVertexQA" >&2; exit 2 ;;
esac

if [[ -z "$seedInput" ]]; then
  echo "Seed input path is required." >&2
  exit 2
fi
if [[ "$seedInput" != /* ]]; then
  seedInput="$PWD/$seedInput"
fi

if [[ -z "${_CONDOR_SCRATCH_DIR:-}" || ! -d "$_CONDOR_SCRATCH_DIR" ]]; then
  echo "Condor scratch directory is not set." >&2
  exit 1
fi
thisScript=$(readlink -f -- "${BASH_SOURCE[0]}") || exit 1
thisDir=$(dirname -- "$thisScript")
cd -- "$_CONDOR_SCRATCH_DIR" || exit 1
rsync -av "$thisDir"/* . || exit 1

echo "Running $thisScript $*"
root.exe -n -q -b "Fun4All_LF_jet_seed.C($nEvents,\"$seedInput\",\"$outDir\",$use_jetcalo,$use_calofitting,$doVertexQA,$nSkip)"
rootStatus=$?
echo "Script done"
exit "$rootStatus"
