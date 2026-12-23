#!/bin/sh
set -eu
cd "$(dirname "$0")"
export MPLBACKEND=Agg
python3 -c 'import sys; assert sys.flags.optimize == 0'
python3 run.py > simulation.txt
python3 checks.py > checks.txt
python3 verify.py > exceptions.txt
python3 proofchecks.py > proofchecks.txt
python3 evidence.py > evidence.txt
python3 discrete.py
python3 rational.py > rational.txt
python3 sensitivity.py > sensitivity.txt
python3 tables.py
