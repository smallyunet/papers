# Sharp Bounds for Disjoint Trades — Version 2 replication materials

Run the following in a disposable copy of the replication directory with Python 3.10.4 and the packages in requirements.txt. Hashes apply before outputs are regenerated. The default commands do not use external services. The plotting script writes the figures next to the manuscript in the parent directory.

    shasum -a 256 -c SHA256SUMS
    python3 validate.py
    python3 finite_test.py
    python3 certificate.py
    python3 audit.py
    python3 inventory.py
    python3 stability.py
    python3 rolling.py
    (cd review && python3 check.py && python3 diagnostics.py)
    (cd raw/deep && python3 geometry.py)
    python3 plots.py

## Guide to the evidence

* Sections 2–6. validate.py exercises the rank implementation and conditional sharpness. finite_test.py checks the roster formula independently by enumerating endpoint assignments and optimizing physical matchings, with distinct movable levels represented by limiting zero gaps. The original open-bound algorithm is in certificate.py. review/qin.py implements the independent visible-graph check of 5,625 archived prefix rows in tables/certificates.csv. The latter and summary.csv retain floating-point ranking for the precision comparison.
* Sections 7–8, Tables 1–2 and Figures 1–3. inventory.py recomputes the current integer ranking results directly from tables/lists.jsonl.gz without any raw rate vector. A record gives panel, date, eligible counts by asset, ordered edges, feasible study targets, and whether the final supplied row is an announced list end. Each edge gives asset index, short and long indices local to that asset, and integer spread in units of 1e-9 bp. Identifiers are local to a daily list. Lists end at the last required exact test. No raw contract names or absolute rates appear. The algorithms do not use an announced end until they reach it. The simulation processes only feasible targets. The main and restricted series each omit one infeasible day. The API stress tests condition on feasibility separately by size.
* In tables/inventory.csv, depth and actual are first feasibility and first attainment. first is actual retention at feasibility, parity is the count floor, open and known are the guaranteed fractions at that point. Suffixes 95, 99 and 100 indicate stopping ranks. The value suffix denotes realized score fraction at the stop. The extra and pass fields give exact rank and immediate 95% success with an outside budget. stability.py reproduces the paired row savings, common-date checks and 4,000 calendar-block intervals with seed 2294. The 16,994 cases count feasible prefix and target combinations on the integer feed, including overlaps across targets.
* Table 3 and appendices. audit.py prints the star calculations, error radii and selected legacy aggregate checks. Its numbered print labels refer to the original draft. Tables pooled, stars, original, observations and null give the underlying diagnostics. review/composition.csv describes unknown-leg exposure. The two archive variants overlap. Neither classifications nor observations imply venue access.
* Tables 4–8 and Figure 4. review/check.py compares independently reconstructed portfolios with extracts from tables/daily.csv.gz. review/bridge.csv gives realized results for three stopping rules. review/diagnostics.py recomputes calendar-block intervals, leave-one-venue estimates and cash comparisons using seed 14159. Its output is recorded in review/diag.txt. In review/sensitivity.csv mean and tail denote B minus A. loM and hiM are mean endpoints and loT and hiT are tail endpoints. Trials use resampled calendar positions with gaps. rolling.py computes trailing ratios, skipping the last observed outcome, with a common 92-observation warm-up. tables/rolling_second.csv restricts those same estimates to the fixed evaluation dates. The headline strategy filters are mode pool and variant main. Review flags use nonzero legs and the 1% diagnostic. In flags.txt each array reports any venue, the sixth venue, and Aster. The first array covers all dates, the second only the worst dates.
* Original table aggregates include other exploratory rules. Net scenarios use linear charges on two-leg turnover. No estimate represents synchronized fills or portfolio returns on posted margin.

## Optional reconstruction from source snapshots

Original venue histories are not included. Exact regeneration needs the frozen inputs. Set PANEL to an absolute directory with panel.npz and markets.csv matching raw/panel.sha256. Files in raw/archive describe their derivation from the original Funding Spy export. The previous study's eligibility index is unused. Supply funding JSON files under raw/deep/cache and price JSON files under raw/value/prices. Consult raw/deep/inputs.csv and raw/value/prices.sha256 for fingerprints. Optional acquisition scripts fetch.py and deribit.py in raw/deep and prices.py in raw/value query public historical endpoints. Run each from its own folder only if a new download is intended. New downloads may diverge.

    (cd raw/deep && python3 external.py && python3 diagnostics.py && python3 stars.py && python3 pooled.py && python3 frontier.py && python3 stress.py)
    (cd raw/value && sh run.sh && python3 more_caps.py)
    python3 certificate.py --raw
    python3 inventory.py --raw
    (cd review && python3 freeze.py && python3 replay.py && python3 bridge.py && python3 qin.py && python3 exposure.py && python3 check.py && python3 diagnostics.py)

Raw stage outputs remain in their own directories. The review step deliberately compares against the archived benchmark in tables. When using newly acquired data, preserve the originals, update benchmark inputs in a separate copy, and revisit all sample-specific assertions. ARCHIVE can point to an alternate absolute directory containing deep/cache and value/prices for the review and inventory scripts. Table and figure labels in the manuscript are manually typeset. Regenerating a table file does not edit the LaTeX.
