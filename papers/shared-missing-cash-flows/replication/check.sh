#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 verify.py > results.log
cmp results.log expected.log
python3 check_pairs.py > checked-pairs.log
cmp pairs.log checked-pairs.log
sh theory/run-checks.sh "$@"
echo 'Round 2 public verification passed.'
