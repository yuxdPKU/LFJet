#!/bin/bash
set -e
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec python3 -Bu /sphenix/user/xyu3/LFJet/analysis/embedding/legacy/track20prod/worker.py "$@"
