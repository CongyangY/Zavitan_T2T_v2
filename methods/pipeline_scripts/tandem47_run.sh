#!/bin/bash
# Run on .47, under tmux. A named scope also excludes concurrent launches.
set -euo pipefail
umask 077
cd /srv/zavitan/Zavitan_T2T_v2_trash47
export XDG_RUNTIME_DIR=/run/user/$(id -u)
export DBUS_SESSION_BUS_ADDRESS=unix:path=$XDG_RUNTIME_DIR/bus
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PATH=/srv/zavitan/shared/miniconda3/envs/trash/bin:/usr/bin:/bin
export TMPDIR=/tmp/zavitan_t2t_v2_trash47
mkdir -p -m 700 "$TMPDIR"
test -O "$TMPDIR" && test ! -L "$TMPDIR" || exit 1
ulimit -s 65536
ulimit -c 0
memory=144G
if [[ ${1:-} == --stress ]]; then memory=64G; fi
exec /usr/bin/systemd-run --user --quiet --scope --unit=zavitan-tandem47 \
    -p Delegate=yes -p MemoryMax="$memory" -p MemorySwapMax=0 -p CPUQuota=4400% -p TasksMax=512 \
    nice -n 10 /usr/bin/python3 -Bu scripts/tandem47.py "$@"
