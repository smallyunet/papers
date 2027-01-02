# Reproducing the funding forecast comparisons

## Quick check

Start in this directory with Python 3.10 and assertions enabled. Use a fresh environment. NumPy and pandas suffice for the tables. Matplotlib is used only for figures.

    python3.10 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt
    python reproduce.py

The check verifies SHA-256 digests of the CSV inputs, reconstructs all 11 table bodies, and compares them with the TeX macros in the parent directory. It recomputes 206 paired intervals in intervals.csv, 24 reversal intervals and 12 volatility intervals. It also checks paired loss cancellation, calendar sensitivity, the residual cost identity, counts of calibration fits and the decomposition of gains by state. Run without Python optimization flags. No script in this directory contacts an exchange.

To rebuild in a disposable copy, use the following commands. They replace rows.tex, intervals.csv and the three vector figures, then compile the paper.

    python reproduce.py --write
    python reproduce.py
    python figures.py
    cd ..
    tectonic main.tex

The checked build used Python 3.10.4 and Tectonic 0.17.0. PDF timestamps and font builds can change binary hashes. Compare the TeX rows, numerical results and rendered pages across environments.

## Reading the files

All named CSV inputs below live in inputs/. Losses are absolute errors in basis points of cumulative funding over the next 24 hours. A target is one eligible venue, family and date. Row counts across splits, training sources and network seeds exceed the number of distinct targets. The main score averages within venue and day, then equally across venues, orientations and dates.

| Files | Contents and use |
|---|---|
| pilot, development | P2 validation MAE by venue and source, then the five P3–P5 development comparisons in Table 1. The pilot file concerns the early architecture benchmark, unrelated to the P9 operational pilot. |
| reversal_daily, reversal | Daily differences and archived estimates for the two directions of the original split in Table 2. High uses trailing volatility. Target outside uses the realized outcome and is diagnostic only. |
| rolling, new | Daily scores for the two main panels in Tables 3–10. The earlier sample uses different tickers. |
| pairs_rolling, pairs_new | Daily scores by direction, the frequency of opposite signs and the mean cancellation amount. Figure 1 and the split checks use these files. |
| decisions, no_development, leave_one | Yearly and pooled decision checks, daily results excluding development families and gains after dropping one family at a time from scoring. Fitted models stay fixed. |
| contributions, fresh_costs | Weighted contributions to 160-round gains and the correction accounting for the additional 2026 panel. |
| fits, states | Fit sizes, fold counts, replay discrepancies and conditional losses with weights. Figure 2 uses the state summaries. |
| bins_rolling, bins_new, volatility | Daily mass and weighted losses relative to adaptive calibration within volatility bins, plus reference estimates for Table 9. |
| coverage, transfer | Date ranges, unique target counts and daily losses for roster, venue and coverage tests in Table 11. Some panels overlap. |

In rolling and new, net averages three single-network losses. joint is the joint tree. mix averages losses **after** blending each single network prediction with the tree. net3 instead averages predictions before scoring. direct uses ordinary absolute-error regression. convex is the static forecast. fixed20, fixed80 and fixed use 20, 80 and 160 residual rounds. adaptive uses the six-state calibration. The move column measures the adaptive correction and move160 measures the 160-round correction. gross, wrong and overshoot with no suffix refer to 160 rounds.

In intervals.csv each contrast is left loss minus right loss. Positive values favor the method on the right. wins counts dates with a strictly positive difference. Figure 3 uses these intervals. Resampling uses 10,000 common circular calendar-block draws with NumPy seed 17. The main block length is 14 days. Missing subgroup dates carry zero mass. Each volatility draw divides its sampled contributions by its sampled mass. Confidence levels are stored as fractions. Table 10 reports the adjusted comparisons. The nominal intervals elsewhere do not correct for prior model selection.

## Training provenance and limits

Use the [pinned FundingFormer repository](https://github.com/smallyunet/FundingFormer/tree/963b81aeeddf6fd4d96ccaff434177e3843e99ad) for the implementations and exact commands. The documents below are relative to its root.

| Phase | Evidence or protocol |
|---|---|
| P0–P2 | Literature review, read-only Funding Spy feasibility audit and a daily-input validation comparison. See README.md and benchmark.py. |
| P3–P5 | STUDY.md, ABLATION.md and COMBINATION.md cover model selection, attention controls and matched forecast construction. |
| P6–P8 | ROLLING.md, EXTREMES.md, REPLICATION.md and FUSION.md describe rolling fits, clipping, complementary asset splits and blend controls. |
| P9 and P9-A | P9.md records the prospective design. Recording stopped before the evaluation period. HISTORICAL.md and HISTORICAL_RESULTS.md describe the earlier historical sample. |
| P10–P11 | RESIDUALS.md, RESIDUAL_RESULTS.md, ADAPTIVE.md, ADAPTIVE_RESULTS.md and BREADTH.md describe the residual trees, nested calibration and exploratory market measures. |

The public inputs begin at the level of aggregated scores. Raw settlements, the private coverage snapshot and contract-level predictions are omitted. The counts and the original decisions admitting individual contracts cannot be independently recovered from the scores. PANEL_SHA256SUMS identifies the compressed historical panels used by the research scripts. It is separate from SHA256SUMS, which covers the public files. Reconstructed data from exchange endpoints can differ by vintage or compression.

For a completed research archive in the original directory layout, the optional command below recreates the public inputs in a separate directory. It requires the P2–P11 run outputs, including P9-A and the reversed assignment in review/. It is unnecessary for the public checks.

    python extract.py /path/to/completed-runs /path/to/new-output

The extractor checks recorded hashes for P11 fits, enforces paired sources and rebuilds absolute errors from the individual forecasts. It compares common daily series across the earlier studies and the calibration replay within 0.000001 bp. The released inference checkpoints use a single training period. Substituting them for models trained at each historical origin would introduce look-ahead.
