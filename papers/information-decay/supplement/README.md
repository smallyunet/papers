# Additional horizon estimates and seven-lag comparison

Use the V2 replication package and the original Lau archive as described in its README. After public.sh has finished, run the following in a writable directory, replacing both paths.

    python3 /path/to/supplement/recompute.py /path/to/prepared-v2

Compare recomputed.csv with the public rows of estimates.csv. The --include-main option requires a local prepared ten-venue project, including panel.npz, markets.csv, pred.npz and mechanism/main_test.npz. Its raw data are not redistributed. The script uses the V2 environment and imports the original peer, common and inference modules.

The summary specification uses the latest spread and its 14-day mean and median. The seven_lags specification replaces all three with the last seven observations as separate regressors. Both use the same expanding median and three peer controls. Differences in bp are paired within date. Intervals are pointwise circular block percentiles over 5,000 resamples of length-28 blocks. The percentage denominator is baseline MAE at that horizon.

Run python3 plot.py with Matplotlib and pandas to regenerate ../horizons.pdf from estimates.csv. The supplied PDF is sufficient to compile the paper. No network or browser is used by these two scripts.
