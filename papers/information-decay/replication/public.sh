#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
(cd external && python3 prepare.py && python3 -c "import numpy as np; np.savez('pred.npz', months=np.arange('2023-10','2025-12',dtype='datetime64[M]').astype('datetime64[D]').astype(int))")
cd mechanism
python3 peer.py --public-only
python3 bounds.py --public-only
python3 value.py --public-only
python3 benchmark.py --public-only
python3 joint.py
python3 joint.py hold
python3 verify.py --public-only
cd ../ssrn-v2
python3 diagnostics.py --public-only
python3 audit_rules.py
python3 reconcile.py
