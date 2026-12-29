#!/bin/bash
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P="${PYTHON:-python3}"
"$P" low.py check
"$P" mesh.py check
"$P" strip.py check
"$P" middle.py check
"$P" counter.py
"$P" limits.py
"$P" proof.py check {21..80}
"$P" audit.py
"$P" identities.py
"$P" transfer.py
"$P" even.py
"$P" odd.py
"$P" empirics.py
echo PASSED
