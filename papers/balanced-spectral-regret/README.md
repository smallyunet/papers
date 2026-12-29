# Spectral Minimax Regret and Common Optimality in Balanced Four-Point Sampling

Yu Wang · 29 December 2026 · Working paper, version 1

[Read the paper](https://research.smallyu.net/pdf/balanced-spectral-regret.pdf) · [BibTeX](https://research.smallyu.net/cite/balanced-spectral-regret.bib) · [Finite values](replication/expected/finite.csv) · [Historical results](replication/expected/panel.csv)

A calendar has four blocks of q dates. Every sample buys four equal amounts at distinct dates, with the same mean date as daily investment. Every date has the same inclusion probability. For q from 2 through 20 the unique minimax-regret distribution has one purchase per block. The all-integer equality remains open. The financial criterion uses the leading small-volatility term of excess mean squared terminal tracking error under stationary dependence.

## Compile

Run `tectonic main.tex` here. Only [main.tex](main.tex) and [joint-intervals.pdf](joint-intervals.pdf) are needed. The figure is supplied as a vector PDF. [figure.py](replication/figure.py) regenerates it with ReportLab from the published estimates.

## Verify the theory

Work in a fresh copy of [replication](replication) with Python assertions enabled. The first command uses only the standard library and can take several minutes. The remaining checks require NumPy. The stress, summary and bootstrap scripts also use pandas. Tested with Python 3.14, NumPy 2.6.0 and pandas 3.1.2. Generated files in this directory can be overwritten. The input witnesses and the expected directory are read only.

```sh
python3 -S exact.py check 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20
python3 certify_limit.py lower price1024.json
python3 certify_limit.py check primal512.json .018019505
python3 certify_limit.py check primal256.json .018019607
python3 draw.py 12 64 257
python3 summary.py 20
python3 bootstrap.py
```

- Each q requires both a saddle and an envelope message. The analytic q = 2 proof is in the paper. The verifier folds the dates by reflection, checks a root enclosure, dual inequalities and Bernstein envelopes, and exports the unfolded probabilities. It reads the witnesses directly without an optimization solver. The frequencies in the finite table are q times angular frequency.
- The lower bound prints 18019282201 in units of 10⁻¹². The upper checks report 247 and 253 distinct endpoints. The example draws use integer sampling with a fixed seed and illustrate the general construction. For the exact finite policies, choose an entire row of an optimal calendar CSV with its stated probability. Dates in CSV files start at 1.
- Compare finite.csv, stress.csv, panel.csv and joint.csv to [expected](replication/expected). The summary script uses the calendars produced by the finite check, evaluates the random-phase illustration independently, and summarizes the published historical table. Allow small floating-point rounding differences.
- The bootstrap uses [monthly.npy](replication/expected/monthly.npy), a numeric array of monthly sums of squared tracking errors. Its axes are start month (January 2021 through June 2026), q (3 through 20), series in [quality.csv](replication/expected/quality.csv) order and policy (optimal, equal mixture). Results use 10,000 common circular resamples at each of three block lengths. The pooled rows average over 53 assets and 18 calendars. The simultaneous bands cover the 18 calendar means.

## Optional reconstruction from price histories

Third-party prices are excluded. All theory checks and the bootstrap can be run without them. To regenerate historical.csv and monthly.npy, use `python3 rebuild.py /path/to/snapshots` with matching CSV files, then `python3 bootstrap.py monthly.npy`. The script locates files recursively by basename and SHA-256. Compare with expected/historical.csv and expected/monthly.npy. The checksum list retains the original relative folder names for provenance. Only the basename and file hash are used.

- The 40 fund series use [Yahoo Finance](https://finance.yahoo.com/) adjusted closes and the 12 equity indices use local closing levels. Symbols in the Index group have a caret prefix at the provider. The files have an ISO date column and a numeric price column, in ascending date order. BTC uses the [Bitstamp BTC/USD](https://www.bitstamp.net/) UTC daily close. The input vintage ends in November 2026. Later vendor adjustments may prevent exact reconstruction. See [snapshot hashes](replication/snapshots.sha256) and [analysis ranges](replication/expected/quality.csv).
- The main rows use all overlapping windows. Recent rows start in 2021 or later. Thin rows take every 4q-th window beginning at the first date. The common-month comparison in the paper uses a separate fixed set of start months. Each bp column is a root mean squared error relative to the initial budget. The relative changes use squared errors in percent. Lower values favor the first rule.

These results concern a budget already on hand. The paper does not assume access to future paychecks. OpenAI Codex assisted in the research, writing, software and typesetting. This manuscript has not been independently refereed.
