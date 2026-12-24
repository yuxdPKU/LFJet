#!/bin/bash

build=new
case "$2" in
  *track_list_run3pp_ana591/*|*DST_TRKR_TRACKS_run3pp_ana591_*) build=ana.591 ;;
esac
source /opt/sphenix/core/bin/sphenix_setup.sh -n "$build" || exit 2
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

if (( $# != 7 && $# != 8 )); then
  echo "Usage: $0 EVENTS TRACK SEED OUTDIR USE_JETCALO USE_CALOFITTING [DO_VERTEX_QA] SKIP" >&2
  exit 2
fi

nEvents=$1
trackInput=$2
seedInput=$3
outDir=$4
use_jetcalo=$5
use_calofitting=$6
if (( $# == 8 )); then
  doVertexQA=$7
  nSkip=$8
else
  doVertexQA=true
  nSkip=$7
fi
case "$doVertexQA" in
  true|false|0|1) ;;
  *) echo "Invalid DO_VERTEX_QA: $doVertexQA" >&2; exit 2 ;;
esac

if [[ -z "$trackInput" || -z "$seedInput" ]]; then
  echo "Track and Seed input paths are required." >&2
  exit 2
fi
if [[ "$trackInput" != /* ]]; then
  trackInput="$PWD/$trackInput"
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
root.exe -n -q -b "Fun4All_LF_jet.C($nEvents,\"$trackInput\",\"$seedInput\",\"$outDir\",$use_jetcalo,$use_calofitting,$doVertexQA,$nSkip)"
rootStatus=$?
echo "Script done"
exit "$rootStatus"
