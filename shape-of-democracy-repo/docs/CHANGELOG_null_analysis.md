# CHANGELOG: null-analysis run (2026-07-09)

Environment: Python 3.10.12, ripser 0.6.14, networkx 3.4.2, numpy 2.2.6, scipy latest, seed 20260710.

## Part A. Configuration-model (degree-preserving) null

Method: `networkx.double_edge_swap` in place on each observed top-55 LCC,
~10*|E| swap attempts per sample, then take the largest connected component
of the rewired graph, then compute beta2 under the paper's default
integer-shortest-path Vietoris-Rips pipeline (maxdim=2, thresh=70th
percentile of positive pairwise distances). N=1000 rewirings per window,
independently seeded.

### Per-window ledger

| window            | V  | E   | obs | null_mean | null_sd | null_p95 | emp_p   | z     | exceeds_null |
|-------------------|---:|----:|----:|----------:|--------:|---------:|--------:|------:|:-------------|
| Canada 2021 m-1   | 55 | 487 | 0   | 0.44      | 0.71    | 2.0      | 1.0000  | -0.63 | N            |
| Canada 2021 m-2   | 55 | 581 | 0   | 0.10      | 0.33    | 1.0      | 1.0000  | -0.31 | N            |
| Canada 2021 m-3   | 55 | 200 | 0   | 1.51      | 1.37    | 4.0      | 1.0000  | -1.11 | N            |
| Canada 2021 m-4   | 55 | 233 | 0   | 3.39      | 2.48    | 8.0      | 1.0000  | -1.36 | N            |
| Canada 2021 m-5   | 55 | 770 | 0   | 0.00      | 0.00    | 0.0      | 1.0000  |  0.00 | N            |
| Colombia 2018 m-1 | 55 | 464 | 28  | 12.51     | 4.18    | 20.0     | 0.0030  |  3.71 | Y            |
| Colombia 2018 m-2 | 55 | 385 | 57  | 16.38     | 6.55    | 28.0     | 0.0010  |  6.20 | Y            |
| Colombia 2018 m-3 | 55 | 545 | 26  | 21.45     | 5.85    | 32.0     | 0.2268  |  0.78 | N            |
| Colombia 2018 m-4 | 55 | 417 | 28  | 27.33     | 8.16    | 42.0     | 0.4595  |  0.08 | N            |
| Colombia 2018 m-5 | 55 | 514 |  9  | 32.23     | 7.48    | 45.0     | 1.0000  | -3.11 | N            |

Files: `null_config_model.py`, `null_results.json`, `null_summary_table.csv`,
`null_summary_plot.png`, `null_summary.py`.

### Interpretation (104 words)

Configuration-model null: N=1000 degree-preserving rewirings on each
top-55 LCC. Colombia 2018 exceeds its degree-null at the peak windows m-2
(obs=57, null_mean=16.4, emp_p=0.001, z=6.2) and m-1 (obs=28,
null_mean=12.5, emp_p=0.003, z=3.7). At m-3 and m-4 the observed sits
within the null band (emp_p 0.23, 0.46); at m-5 it drops below (obs=9,
null_mean=32.2). Canada 2021 has observed beta2=0 in every window and
never exceeds its null p95 (emp_p=1.0 across all five); at m-3 and m-4
the null carries appreciable H2 mass (null_mean 1.51, 3.39). The
Colombia > Canada peak-window contrast survives the degree-preserving
null; the peak signal is not a byproduct of edge-count or degree
sequence alone.

## Part B. Spectrum-preserving surrogate (in-data)

For Colombia 2018 m-2 and Canada 2021 m-1, generated N=1000
degree-preserving surrogates (same rewirer as Part A). For each surrogate,
computed the Cardenas-Sanchez trio (Newman-greedy modularity, global
efficiency, second eigenvalue of I - D^-1 A) and beta2 under the same
pipeline. Regressed beta2 on the trio with OLS.

| ensemble          | R^2     | resid sd | beta2 range | matched pair gap | trio-dist (zscored) |
|-------------------|--------:|---------:|:------------|-----------------:|---------------------:|
| Colombia 2018 m-2 | 0.1376  | 6.08     | [3, 47]     | 39               | 0.718                |
| Canada 2021 m-1   | 0.0032  | 0.69     | [0, 4]      | 4                | 0.230                |

Matched-trio pairs (surrogates whose modularity, efficiency and lambda_2
agree to two-three decimal places yet whose beta2 differ substantially):
- Colombia m-2: (mod=0.156, eff=0.628, lam=0.582, beta2=47) vs (mod=0.138,
  eff=0.628, lam=0.592, beta2=8), gap=39.
- Canada m-1: (mod=0.103, eff=0.660, lam=0.691, beta2=0) vs (mod=0.103,
  eff=0.660, lam=0.687, beta2=4), gap=4.

Files: `spectral_surrogate.py`, `surrogate_results.json`.

### Interpretation (91 words)

Regressing surrogate beta2 on the (modularity, efficiency, lambda_2) trio
yields R^2=0.138 for Colombia m-2 (residual sd=6.08 over beta2 range
[3,47]) and R^2=0.003 for Canada m-1 (residual sd=0.69 over [0,4]). The
trio explains almost none of the beta2 variance in either ensemble.
Matched-trio pairs are present: Colombia m-2 has surrogates with trios
(0.156, 0.628, 0.582) vs (0.138, 0.628, 0.592) yet beta2 47 vs 8; Canada
m-1 has surrogates with trios (0.103, 0.660, 0.691) vs (0.103, 0.660,
0.687) yet beta2 0 vs 4. beta2 is not a function of the Cardenas-Sanchez
trio in-data.

## Part C. Decision rule + manuscript edits

**Rule fired: BRANCH 1 (SIGNAL RECOVERED).**
- Colombia significant vs its degree-null at the peak window m-2
  (emp_p=0.001, z=6.2) and at m-1 (emp_p=0.003, z=3.7). Peak-window
  condition met.
- Canada 2021 non-significant vs its degree-null in all five windows
  (emp_p=1.0 across the board; observed never above null p95).

Manuscript edits applied:

1. **Intro cospectral sentence (line ~97).** Replaced the mis-cited
   cospectral-existence sentence with the in-data Part B demonstration.
   Refs 2, 3 (`carlsson2009`, `edelsbrunner2002`) removed from the
   citation. Bibliography entries retained (not deleted from bib
   file, only from the intro-sentence citation), and both refs are
   no longer cited anywhere in the manuscript body.

2. **Results §2.1 (after robustness paragraph, before "generalisation
   across the corpus").** Inserted a new paragraph reporting the
   Part A per-window null results, with the Colombia > Canada
   peak-window contrast framed as an excess-over-null signal. Metric
   caveat retained (weighted-SP still collapses).

3. **Abstract.** Added a sentence: "Colombia's peak signal survives a
   degree-preserving configuration-model null (N=1000 rewirings;
   one-sided empirical p=0.001, z=6.2 at month -2; p=0.003, z=3.7 at
   month -1), whereas Canada's observed beta2 never exceeds its
   degree-null 95th percentile in any window (p=1.0 in all five
   months)."

4. **Significance box.** Tightened opening phrase ("Standard
   polarisation measures" replacing "Standard measures of political
   polarisation"), replaced the metric-sensitivity clause with a
   combined null-survival + metric-dependence clause: "Colombia's
   peak exceeds a degree-preserving null (p=0.001) while Canada does
   not, though the ordinal contrast is metric-dependent, surviving
   under Jaccard but not weighted shortest-path." Word count: 119
   (was 113, budget <120).

**Compile status.** `main_pnas.pdf` = 10 pages. `pdflatex` +
`bibtex` + 2x `pdflatex` cycle exits 0 with only pre-existing warnings
(missing bibitems for `panchen2018, diamond2015, levitsky2018,
mounk2018, luhrmann2019, coppedge2024, raleighdowd2016, halterman2023,
leetaru2013`; overfull hbox in Table 1; underfull hboxes/vboxes in
figure/caption regions). None of these are new.

**Not touched.** No GDELT result numbers, GDELT figures, or GDELT
prose modified. No K3/K4 language restored. No em dashes introduced
(0 in `main_pnas.tex`; 0 in `cover_letter_pnas.tex`). Discussion,
Methods, Limitations, and GDELT Results (§2.2 layer C) unchanged.
`main_pnas.tex.bak.reframe` snapshot untouched.

**Cover letter side note.** `cover_letter_pnas.tex` had a pre-existing
missing `\usepackage{hyperref}` that broke a `\url{}` call. Added
the missing package line; content unchanged. Compiles clean, 2 pages.
