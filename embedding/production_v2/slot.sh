#!/bin/bash
set -eu
umask 077
ulimit -c 0
here="$(cd "$(dirname "$0")" && pwd)"
export USER=xyu3 LOGNAME=xyu3 HOME=/sphenix/u/xyu3
export LFSTORE="$(cat "$here/store")"
export LF_RETRY="$2"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /usr/bin/python3 -B "$here/slot_guard.py" --timeout 17500 -- /bin/bash --norc -c 'set -e; source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null; exec python3 -Bu "$@"' task "$here/bundle.py" "$1"
