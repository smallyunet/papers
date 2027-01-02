# Forecasting Perpetual Funding Rates

**Prediction Heads, Residual Learning, and the Limits of Model Complexity**

Yu Wang · Independent Researcher · Working paper · First draft 1 January 2027 · Revised 2 January 2027

[Paper](https://research.smallyu.net/pdf/fundingformer.pdf) · [BibTeX](https://research.smallyu.net/cite/fundingformer.bib) · [LaTeX and replication ZIP](https://research.smallyu.net/source/fundingformer.zip) · [Replication guide](replication/README.md)

How much does the network add once the tree can also combine recent funding forecasts? On 1,341 dates the network's mean absolute error is 9.33% below direct LightGBM and 0.48% below a tree with a similar output. The second interval includes zero. Averaging their forecasts helps on the rolling panel. On 541 earlier dates with different tickers the gain over the network is uncertain. A state-dependent correction fails to beat both a short residual tree and the blend consistently.

These are retrospective forecast comparisons. The prospective pilot contributes no scores. The paper has not been peer reviewed. OpenAI Codex assisted with research, implementation, analysis, writing and typesetting as disclosed in the paper.

## Build the paper

From this directory run the following command with Tectonic (tested with 0.17.0).

    tectonic main.tex

The compiler needs only main.tex, rows.tex, blending.pdf, weights.pdf and intervals.pdf plus standard TeX resources. A first run may fetch TeX packages. With a populated cache use the --only-cached option. The PDF has 21 pages, 11 tables and three figures.

## Check the numbers

The [replication directory](replication/) includes daily losses and other aggregates, checksums, the scripts for the tables and figures, and a map of the underlying experiments. It supports verification without a GPU or exchange credentials. The original settlement files, individual forecasts and fitted rolling models are excluded.

The [training code](https://github.com/smallyunet/FundingFormer/tree/963b81aeeddf6fd4d96ccaff434177e3843e99ad) documents the input schema and training protocols. The [released weights](https://huggingface.co/smallyuhf/FundingFormer/tree/2bb40cd2fc8656b3db151a7c8b0d766ffdd674c6) are a separate fixed candidate. They cannot recover the rolling backtest.
