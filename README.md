# Yu Wang · Working papers

[Browse papers](https://research.smallyu.net/) · [BibTeX](docs/cite) · [PDF checksums](docs/SHA256SUMS)

These working papers are ordered by the date of the first draft. Each PDF points to the latest public revision. Dates refer to manuscripts and do not indicate journal publication or peer review.

| First draft | Revised | Paper | Materials |
|---|---|---|---|
| 2027-01-01 | 2027-01-02 | [Forecasting Perpetual Funding Rates](https://research.smallyu.net/pdf/fundingformer.pdf) | [Source and replication](papers/fundingformer) · [ZIP](docs/source/fundingformer.zip) |
| 2026-12-29 | 2026-12-29 | [Shared Missing Cash Flows and Exact Relaxation](https://research.smallyu.net/pdf/shared-missing-cash-flows.pdf) | [Source and replication](papers/shared-missing-cash-flows) |
| 2026-12-29 | 2026-12-29 | [Spectral Minimax Regret and Common Optimality in Balanced Four-Point Sampling](https://research.smallyu.net/pdf/balanced-spectral-regret.pdf) | [Source and replication](papers/balanced-spectral-regret) |
| 2026-12-24 | 2026-12-24 | [A Logarithmic Transition in the Identification of Dollar-Cost Averaging Returns](https://research.smallyu.net/pdf/dca-identification.pdf) | [Source and replication](papers/dca-identification) |
| 2026-12-23 | 2026-12-23 | [How Deep Must a Funding Leaderboard Be?](https://research.smallyu.net/pdf/funding-leaderboards.pdf) | [Source and replication](papers/funding-leaderboards) |
| 2026-12-23 | 2026-12-23 | [Catching Up After Missed Contributions](https://research.smallyu.net/pdf/missed-contributions.pdf) | [Source, checks and worksheet](papers/missed-contributions) |
| 2026-12-22 | 2026-12-23 | [How Quickly Does Funding Information Decay?](https://research.smallyu.net/pdf/information-decay.pdf) | [Source and public replication](papers/information-decay) |
| 2026-12-21 | 2026-12-23 | [Sharp Coverage Bounds for Overlapping Backtests](https://research.smallyu.net/pdf/overlapping-backtests.pdf) | [Source and replication](papers/overlapping-backtests) |
| 2026-12-20 | 2026-12-23 | [Performance Reversals in Value Averaging](https://research.smallyu.net/pdf/value-averaging.pdf) | [Source and replication](papers/value-averaging) |

## Replication

Each paper has a self-contained LaTeX source directory. The figures are included, so no market data are needed to compile the PDFs. To reproduce calculations, work in a fresh copy of the relevant paper, starting in its `replication/` directory unless indicated otherwise. Scripts write derived files and may overwrite earlier results. Use Python 3.10 with assertions enabled. Install the local `requirements.txt` where supplied.

For missed contributions, overlapping backtests and value averaging, each row of `monthly.json` gives the local filename, source URL and SHA-256 digest of a Kenneth French Data Library archive. Value averaging also uses Bitstamp responses listed in `crypto-source.json`. Place the unmodified inputs under the specified filenames in `replication/data/`. The original URLs may now return a different vintage. A checksum mismatch means the input has changed and the exact historical calculations cannot be verified with that file.

- **Perpetual funding forecasts** — Use the [replication guide](papers/fundingformer/replication/README.md) to check 11 tables, 242 intervals and three figures from score aggregates. Retraining requires the original market panels.
- **Shared missing payments** — Run the [public checks](papers/shared-missing-cash-flows/replication/README.md) to verify conflict costs, aggregates and synthetic cases. The historical cash-flow records and witnesses are excluded.
- **Balanced four-point sampling** — Follow the [verification guide](papers/balanced-spectral-regret) for the finite certificates through 80 dates per block, the bounded remainder and the monthly tracking losses. Use Python 3.14 with the pinned dependencies for this paper. Raw third-party prices are excluded.
- **DCA identification** — Run `python3 -B check.py` from [the paper directory](papers/dca-identification) to reproduce the finite bounds, drift minima and three-deposit gaps. With NumPy and SciPy, run `python3 -B check_horizons.py` for the 120- and 240-month estimates. No market data are required.
- **Funding leaderboards** — Follow the [replication guide](papers/funding-leaderboards/replication/README.md) to check the bounds and reproduce the search and portfolio comparisons from the bundled prefixes and aggregates. The original market snapshots are excluded.
- **Missed contributions** — Use a C++17 compiler with 128-bit integer support. Run `sh theory.sh` without market data. With the four ZIP files, run `sh empirical.sh data`, then `python3 recovery.py manual/runs.csv`. Compare the two resulting breakdowns with [expected](papers/missed-contributions/replication/expected). The [Chinese worksheet](papers/missed-contributions/worksheet.html) can be opened locally.
- **Funding spreads** — Follow the [public data instructions](papers/information-decay/replication/README.md) to obtain Tony Lau’s archive. Run `sh public.sh` and then `python3 ../supplement/recompute.py .`. Compare the public rows to [the horizon estimates](papers/information-decay/supplement/estimates.csv). The separate ten-venue snapshot is excluded. The public scripts alone cannot reproduce that panel.
- **Overlapping backtests** — Run `sh reproduce.sh` with the US monthly ZIP. The last step checks numerical entries against the LaTeX manuscript.
- **Value averaging** — Run `sh reproduce.sh` with both sets of inputs. The package includes the example paths and certificates used in the computational checks.

## Updating the collection

1. Put the manuscript and figures in `papers/<slug>/`. Use a stable folder name, a `main.tex` file and a plain-text `pdftitle={...}` entry. Keep the same slug across revisions to preserve links.
2. Edit [catalog.json](catalog.json) and the table above. Preserve the initial date when revising a paper. Set the new revision date and check the page count.
3. Run `python3 build.py` with Tectonic and Poppler’s `pdftoppm` installed. Use `--offline` with a populated TeX cache or `--site-only` to reuse existing PDFs and previews.
4. Check the generated pages, citations and PDFs. Review the staged files for personal information and third-party data. Commit sources and generated files together. GitHub Pages serves `docs/` from `main`. The Git history tracks public revisions from this collection’s first release onward.
