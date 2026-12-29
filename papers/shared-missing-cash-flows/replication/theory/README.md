# Shared Missing Cash Flows and Exact Relaxation — synthetic theory checks

Use CPython 3.10 in a fresh environment. Install with python3 -m pip install -r requirements.txt and run sh run-checks.sh. Use sh run-checks.sh full to also reproduce the earlier exhaustive calendar suite. The scripts use assertions. The runner compares output against expected/*.log. A solver returning unknown is not a proof. The test inputs are synthetic, including negative tests of deliberately weakened assumptions. The empirical pipeline, private market data and the historical aggregation results are excluded. sample.py supplies only the original constant and NumPy alias. Run the tests through the runner, as some imported research modules have separate command-line modes for private data.

* boundaries.py tests Propositions 4 and Theorems 5 and 10–12.
* arbitrary.py compares raw paths with projected covers, and tests graph constructions.
* independent.py implements fixed-witness packing, partition checks, repeated-date and integer guards, and the planar reference scan.
* flowcheck.py compares signed implications against explicit enumeration.
* edge_tests.py checks the failed construction and the one-settlement reduction.
* verify.py is the earlier benchmark, included in full mode.
