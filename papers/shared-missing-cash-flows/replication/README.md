# Verification guide

Use a fresh directory and CPython 3.10 with assertions enabled. The aggregate verifier needs only the standard library. It reads the anonymized conflict systems, recomputes their exact minimum discard costs and intersects the resulting bounds with the previous revision. Run

    python3 verify.py

For the synthetic checks use

    python3 -m pip install -r requirements.txt
    sh check.sh full

The full mode includes the older exhaustive calendar suite. Omitting full runs a shorter suite. The checks are offline after installation. They write new logs and the two endpoint tables in this copy. The code in theory has a separate guide for synthetic tests. Command-line modes for internal market inputs should be left unused.

## What the files mean

* The two *_scores.csv tables provide fixed and ambiguous counts, separate row bounds, netted and grouped bounds, and earlier feasible scores. The *_revised.csv files are the starting certificates of revision 2.1. Fields called outer are mathematically valid bounds conditional on the recorded certificates. Fields called feas are scores attained by candidate paths. Each date has one row. Divide a sum by 183808 or 51200 for a fraction in the two- or ten-venue case.
* conflicts.json.gz stores 49 directional problems with positive and negative multiplicities after identical portfolios have been merged. A direction of -1 is a minimization. Pairs and cores contain zero-based row indices of incompatible demands. The core list may contain redundant clauses or pairs. The discrete master discards rows to meet all supplied conflicts. It solves by exact include/exclude recursion and connected components. The signed witness score excludes the fixed term. Prior bounds can still be tighter, including cases in which a better witness already meets the prior bound.
* The *_endpoints.csv tables reconstruct revision 3. Only 9 of 1536 daily endpoints remain unresolved. Exactness of a summed minimum or maximum requires equality at all dates for that direction. An individual interval describes uncertainty about an extremum. It is not a confidence interval.
* The *_baseline.csv tables report per-day separate estimates under broad support, prior cadence and zero fill. The day field counts days since 1970-01-01. The prior-cadence exercise still includes all recorded payments. Its three ambiguous two-venue daily optima are reported in the text. Their continuous certificates are private.
* sensitivity.csv contains one row per screen. The clean60 label is an internal name for a search of 30, as recorded in the N column. Screen crypto uses symbols present in a crypto metadata list, which does not certify either leg. No 60-candidate day survives in the retained ten-venue sample if both categories must be known. robust.csv contains independent draw seeds and thresholds. The latter table uses the earlier grouped bound.
* The *_mask.csv files remove the asset identifier. At each date and threshold they give integer counts for 32 draws. The verifier checks inclusion of each realized contrast and reports how often a narrower box excludes it.
* check_pairs.py tests the two same-side formulas by direct real arithmetic, then compares the weighted master with brute force. The theory directory contains the earlier paired, complexity, interval duality and sweep tests.

## Evidence boundary

The public release verifies the optimization of the supplied discrete systems, aggregate arithmetic, masking inequalities and synthetic instances. Input conflicts, attained scores, prior certificates and screens are supplied data. Verifying them against actual historical payments requires the separate private archive, including raw histories, opening prices, orderings, time calendars and cash-flow witnesses. Publishing raw third-party inputs is outside this release. Synthetic tests cannot establish priority, external validity, or formal correctness of solver implementations.
