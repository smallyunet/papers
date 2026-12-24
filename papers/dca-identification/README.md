# A Logarithmic Transition in the Identification of Dollar-Cost Averaging Returns

Yu Wang · Working paper · Version 2 · 24 December 2026

## Build the paper

Run the following commands from the folder containing main.tex.

    tectonic main.tex

The bundle contains all equations, tables, references and both vector figures. Tectonic may download TeX packages on its first run. Alternatively, use two passes of pdflatex with a standard TeX Live installation. The verified build used Tectonic.

## Basic replication

Use Python 3.10 or newer with assertions enabled.

    python3 -B check.py

The driver copies the scripts to a temporary directory, regenerates six outputs and compares them with the archived versions. These checks require only the standard library.

- replication/finite.py generates the 192 rows of finite upper bounds for Table 1 and Figure 2.
- replication/verify.py checks the finite projection examples and two supplementary parity calculations without correction slots.
- replication/verify_order.py checks kernel values, square-node weights, slot geometry and a feedback example.
- replication/verify_transition.py checks tensor identities and the Laplace representation on finite examples, samples polynomial inequalities and cross-checks the finite bounds.
- replication/actual.py constructs the matched cell laws in Section 8.5. It checks positivity and the row, column, sum and conditional moment constraints. It computes the drift minima and three-deposit gaps in Table 2 at two precision levels. The reported error bounds cover truncation of the series only.
- replication/audit.py recomputes the two exact finite witnesses, the drift minima and three columns of finite bounds using separate formulas. It also checks a small coordinate-count example and the polynomial identity in Proposition 1.

## Longer-horizon estimates in Table 2

Use an environment with NumPy and SciPy. The tested versions are Python 3.10.4, NumPy 1.26.4 and SciPy 1.10.1.

    python3 -B check_horizons.py

This runs replication/horizons.py and compares 36 output rows with replication/horizons.csv. To print all rows directly run

    python3 -B replication/horizons.py

The four grids use 4, 8, 16 and 32 subdivisions per cell. The state grid shrinks with the number of steps left. The script checks the interpolation range, compares the two finest grids and checks the three-deposit gap against the high-precision series. The mesh comparison is a numerical diagnostic. All gaps are natural-log basis points for the entire plan. Jplus and Jminus are unscaled expected natural logarithms. The examples use synthetic processes and no market data.

## Figures and scope

To redraw the vector figures with Matplotlib installed, run

    python3 figures.py

Figure 1 is schematic. Figure 2 displays orders 1 through 34 with the vertical axis cropped at 0.01 log basis points. The computations check selected finite calculations. They cannot establish the infinite-horizon theorems, external priority or the size of an empirical effect.
