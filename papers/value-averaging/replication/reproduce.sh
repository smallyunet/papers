#!/bin/sh
set -eu
cd "$(dirname "$0")"
export MPLBACKEND=Agg
python3 -c 'import sys; sys.exit("Enable assertions for replication") if not __debug__ else None'
mkdir -p results
for program in construct check run certify longcheck audit onset bounds directional prefix_bound crosscheck direct_bound general extensions figures verify independent; do
  python3 "$program.py"
done
