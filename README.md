<p align="center"><img src="assets/banner.svg" alt="The shape of democracy: two topological instances of political fragmentation" width="100%"></p>

<p align="center">
  <img src="https://img.shields.io/badge/status-manuscript-000000?style=flat-square" alt="status: manuscript">
  <img src="https://img.shields.io/badge/data-Twitter%20elections%20%C2%B7%20GDELT-000000?style=flat-square" alt="data: Twitter election corpus and GDELT">
  <img src="https://img.shields.io/badge/python-3.10-000000?style=flat-square" alt="python 3.10">
  <a href="shape-of-democracy-repo/LICENSE"><img src="https://img.shields.io/badge/license-MIT%20code%20%C2%B7%20CC%20BY%204.0%20data-000000?style=flat-square" alt="license: MIT for code, CC BY 4.0 for derived data"></a>
</p>

Common polarization measures (modularity, global efficiency, the Fiedler value λ₂) are computed from a network's edges alone, so they cannot see interaction among three or more groups at once. This project computes persistent homology on Twitter mention networks from the election corpus of Cárdenas-Sánchez et al. (2022) and on the GDELT country-to-country event network (January 2020 to May 2026), then tests what it finds against a degree-preserving null, against the spectral measures themselves, and across distance metrics. The electoral signal survives the null but depends on the metric; the international signal is a clear cooperation-conflict asymmetry with two explanations the data cannot yet separate.

Alejandro Feged-Rivadeneira, Daniel Cárdenas-Sánchez, Andrés Miguel Sampayo, M. Rodríguez-Prieto · [Manuscript (PDF)](shape-of-democracy-repo/manuscript/main_pnas.pdf) · **Full documentation: [`shape-of-democracy-repo/README.md`](shape-of-democracy-repo/README.md)**

## Highlights

<table>
<tr>
<td align="center" width="25%"><h3>57 vs 0</h3><sub>peak β₂, Colombia 2018 vs Canada 2021, two months before the vote (integer shortest-path metric)</sub></td>
<td align="center" width="25%"><h3>z = 6.2</h3><sub>Colombia's peak above 1,000 degree-preserving rewirings (p = 0.001)</sub></td>
<td align="center" width="25%"><h3>R² = 0.138</h3><sub>share of β₂ variance that modularity, efficiency and λ₂ explain across 1,000 surrogates</sub></td>
<td align="center" width="25%"><h3>50.8 vs 2.5</h3><sub>mean independent cycles per month, cooperation vs conflict, GDELT 2020 to 2026</sub></td>
</tr>
</table>

- **Higher-order structure appears where modularity does not separate the cases.** At the integer shortest-path metric, β₂ > 0 in 14 of the 16 election series. Colombia 2018, a six-candidate first round with modularity at or below 0.39, reaches β₂ = 57. Canada 2021, with modularity at or above 0.40, stays at β₂ = 0 in all five months.
- **Colombia's peak is more than its degree sequence.** Against 1,000 degree-preserving rewirings, Colombia exceeds its null at month −2 (p = 0.001, z = 6.2) and month −1 (p = 0.003, z = 3.7), but not at months −3 to −5. Canada never exceeds its null 95th percentile (p = 1.0 in all five months).
- **The spectral trio does not determine β₂.** Regressing β₂ on modularity, efficiency and λ₂ across 1,000 surrogates gives R² = 0.138 for Colombia and 0.003 for Canada. Two Colombia surrogates with the same efficiency (0.628) and similar modularity and λ₂ differ in β₂ by 39 (47 vs 8).
- **International cooperation is cycle-rich; conflict is tree-like.** On the Goldstein-signed GDELT network, the cooperation layer carries 21 to 79 independent cycles per month (mean 50.8), the conflict layer 0 to 19 (mean 2.5). The United States sits in 24 of the 25 most persistent cooperation triangles; China-Iran-Russia is the one non-US exception (46 of 77 months). See the caveats below before reading this as a finding about power.

<p align="center"><img src="shape-of-democracy-repo/outputs/null_summary_plot.png" alt="Observed beta-2 against the configuration-model null for Colombia 2018 and Canada 2021" width="90%"></p>
<p align="center"><sub>Observed β₂ (red) against the degree-preserving null (violins, 1,000 rewirings of the top-55 component) for Colombia 2018 and Canada 2021, one to five months before the vote; stars mark windows above the null 95th percentile.</sub></p>

Manuscript Figures 1 and 2 are PDFs: [Colombia vs Canada 2-skeleton panels](shape-of-democracy-repo/figures/twitter_colombia_story.pdf) and [monthly trajectories of all election series](shape-of-democracy-repo/figures/twitter_monthly.pdf).

## What is here

Everything lives in [`shape-of-democracy-repo/`](shape-of-democracy-repo/). Its [README](shape-of-democracy-repo/README.md) has the file-by-file layout, environment and commands.

| Path (inside `shape-of-democracy-repo/`) | Contents |
|---|---|
| [`data/`](shape-of-democracy-repo/data/) | `twitter_elections_monthly.csv`: spectral trio and β₀, β₁, β₂ per election-month (16 series, 5 monthly windows each). `layerC_signed_trajectory.csv`: GDELT country network per month (77 months, January 2020 to May 2026), with nodes, edges and cycle rank for the full, cooperation and conflict layers. `layerC_spectral_monthly.csv`: distance-Laplacian Fiedler bimodality per month. |
| [`outputs/`](shape-of-democracy-repo/outputs/) | Degree-preserving null (`null_config_model.py`, `null_results.json`, `null_summary.py`, `null_summary_table.csv`, `null_summary_plot.png`). Spectral-trio surrogate test (`spectral_surrogate.py`, `surrogate_results.json`). Metric robustness (`robustness_results.json`). Construct checks against the effective number of parties (`task3_enp_*`) and the Portland Soft Power 30 (`task7_softpower_*`). Weighted shortest-path diagnostic (`weighted_sp_sanity.py`). Figure 1 wrapper (`regen_fig1.py`). |
| [`scripts/`](shape-of-democracy-repo/scripts/) | `p15_elections_monthly.py`: mention graphs, spectral trio and Vietoris-Rips persistent homology per election-month. `p15_networks_skeletons.py`: helpers. `p15_story_colombia.py`: Figure 1 source. `robustness_persistence_check.py`: metric sweep. |
| [`queries/`](shape-of-democracy-repo/queries/) | `layerC_country_country.sql`: the BigQuery aggregate behind the GDELT network. |
| [`docs/`](shape-of-democracy-repo/docs/) | `ROBUSTNESS_REPORT.md`: metric-fragility report. `CHANGELOG_null_analysis.md`: per-window null and surrogate ledger, with the decision rule. |
| [`figures/`](shape-of-democracy-repo/figures/) | Figure 1 (Colombia vs Canada) and Figure 2 (all election series), PDF. |
| [`manuscript/`](shape-of-democracy-repo/manuscript/) | `main_pnas.pdf`, the manuscript. |
| [`LICENSE`](shape-of-democracy-repo/LICENSE) | MIT, for the code. |

## Reproduce

Environment used for every reported number: Python 3.10.12, ripser 0.6.14, networkx 3.4.2, numpy 2.2.6, recent pandas and scipy. Deterministic seed `20260710`. There is no requirements file.

```bash
pip install ripser==0.6.14 networkx==3.4.2 numpy==2.2.6 pandas scipy matplotlib
```

Before running anything:

- **The raw tweets are not in this repository.** The Twitter pipeline needs the corpus of Cárdenas-Sánchez et al. (2022), one CSV per election named as in `data/twitter_elections_monthly.csv` (for example `Colombia 2018.csv`), with columns `Author Name`, `Date`, `Text`, `Retweets`, `Favorites`. See `scripts/p15_elections_monthly.py` for the expected layout.
- **The scripts carry absolute paths** from the environment where they were run (`/sessions/.../mnt/...`). In `outputs/null_config_model.py` set `BASE` (the raw tweet folder), `LEDGER` and the cache paths; in `outputs/null_summary.py` set the input and output paths. Check the top of every other script the same way.
- `null_config_model.py` resumes from its ledger and skips windows already present. To recompute, point `LEDGER` at a new file, not at the shipped `outputs/null_results.json`.
- Without the raw tweets you can still check each reported number against the derived files in `data/` and `outputs/`.

Commands, run from inside `shape-of-democracy-repo/`:

```bash
# Degree-preserving null (Section 2.1): 10 windows x 1,000 rewirings
python3 outputs/null_config_model.py "Colombia 2018"
python3 outputs/null_config_model.py "Canada 2021"
python3 outputs/null_summary.py          # writes null_summary_table.csv and null_summary_plot.png

# Spectral-trio surrogate test: R², residual sd, matched pairs for Colombia m-2 and Canada m-1
python3 outputs/spectral_surrogate.py "Colombia 2018"
python3 outputs/spectral_surrogate.py "Canada 2021"

# Election trajectories (Figure 2, Methods): writes data/twitter_elections_monthly.csv
python3 scripts/p15_elections_monthly.py

# Figure 1: patches the source figure script in place, runs it, restores it
python3 outputs/regen_fig1.py            # writes figures/twitter_colombia_story.pdf
```

The robustness sweep, the effective-number analysis and the soft-power check have scripts in the tree but no documented command yet.

## Method in brief

- **Electoral conversation (Twitter).** For each election, the 150 days before the vote are split into five monthly windows. Each window gives a mention graph on the 250 most active accounts (up to 30,000 tweets sampled per month), with edges weighted by retweets plus favorites. The spectral trio follows Cárdenas-Sánchez et al. (2022): greedy modularity, global efficiency, and λ₂ of the random-walk Laplacian. β₂ is the number of H₂ bars in the Vietoris-Rips filtration (ripser, maxdim 2) on shortest-path distances within the top-55-by-degree connected component, thresholded at the 70th percentile of positive distances. β₀ and β₁ are read from the full graph, so the three numbers are coordinates of the same network, not one Betti vector.
- **Degree-preserving null.** `networkx.double_edge_swap` with about 10·|E| swaps per sample, 1,000 samples per window, one-sided empirical p = (#null ≥ observed + 1) / (N + 1). Run for Colombia 2018 and Canada 2021.
- **Spectral-trio surrogate test.** On 1,000 degree-preserving surrogates each for Colombia month −2 and Canada month −1, β₂ is regressed on the trio by OLS, and surrogate pairs with close trios but different β₂ are identified. The surrogates preserve the degree sequence; the test asks whether the spectral trio predicts β₂ across them. (Earlier documentation called this a "spectrum-preserving surrogate".)
- **Metric robustness.** β₂ recomputed under integer shortest-path, weighted shortest-path (distance = 1/weight) and Jaccard distance on shared interlocutors, with lifetime thresholds.
- **International cooperation (GDELT).** A monthly country-to-country graph, January 2020 to May 2026, from the BigQuery aggregate in `queries/` (it reads `gdelt-bq.full.events` from January 2015; the file estimates about 2 USD per run). Edges are split by Goldstein sign (cooperation: edge mean above +0.5; conflict: below −0.5) and reduced to a backbone at quantile q = 0.93. The analysis counts cycle rank per month and tracks the persistence of length-3 cooperation cycles. On the mixed-sign graph β₂ = 0 in all 77 months, so the pipeline does not produce higher-order structure where interactions are pairwise.
- **Construct checks.** Peak β₂ against the Laakso-Taagepera effective number of parties or candidates (14 elections). Months spent in persistent cooperation cycles against the Portland Soft Power 30 (2019 edition, 24 countries).

## Status and limitations

Manuscript. The PDF here is the draft of 10 July 2026. The authors present the work as an exploratory diagnostic, not as a confirmed measurement of democratic erosion. Two extensions, an operationalization of Nye's soft and hard power on the signed networks and a coupled internal-external hypothesis for democratic erosion, are registered but not executed.

What the analysis does not show:

- **A metric-independent contrast.** The Colombia-Canada separation depends on how distance between users is measured ([`ROBUSTNESS_REPORT.md`](shape-of-democracy-repo/docs/ROBUSTNESS_REPORT.md), verdict "fragile"). Under integer shortest-path every H₂ bar has persistence exactly 1: β₂ counts tetrahedral shells present at ε = 1 that fill in at ε = 2, not long-lived cavities. Under weighted shortest-path β₂ = 0 on all four graphs tested. Under Jaccard the order holds (Colombia 12 and 6, Canada 4 and 1), but lifetimes are 0.006 to 0.017, close to the diagonal.
- **A null test of the whole corpus.** The degree-preserving null covers two elections (ten windows). The other series are not tested against it.
- **Sixteen independent elections.** The 16 series are 14 elections: Colombia 2018 enters as three sub-corpora (abbreviated, non-candidate-tagged, full) with peaks of 57, 49 and 45. That spread is comparable to the spread across configuration choices within one sample ([12, 60]).
- **External validation.** Both construct checks point the expected way, and both confidence intervals include zero. Effective number: Spearman ρ = 0.52 (permutation p = 0.057, n = 14, bootstrap 95% CI [−0.06, 0.88]). Soft power: ρ = 0.37 (permutation p = 0.077, n = 24, CI [−0.14, 0.76]).
- **Why cooperation and conflict differ.** The cycle asymmetry fits two readings the pipeline cannot separate: a real topological asymmetry, or the sociology of event data (cooperation reported through multilateral summits, conflict concentrated on a few war dyads). US anchoring of cooperation cycles is also what GDELT's English-language, US-centric source over-sampling would produce. The decisive tests need event-level source metadata that the aggregate extract does not keep.
- **Stable absolute counts.** Across backbone quantiles q = 0.85 to 0.97 the asymmetry persists at every q, but mean cooperation cycles range from 146 to 15 and conflict cycles from 6.4 to 0.6. Bootstrap intervals are not yet computed.
- **Voters.** The Twitter corpus over-samples activist users and describes the conversation, not the electorate. API changes in 2023 end the corpus at the last election Cárdenas-Sánchez et al. processed.

## Citation

```
Feged-Rivadeneira, A., Cárdenas-Sánchez, D., Sampayo, A. M., & Rodríguez-Prieto, M. (2026).
Two topological instances of political fragmentation: multi-pole electoral conversation
and asymmetric international cooperation. Manuscript.
```

This work builds on:

Cárdenas-Sánchez, D., Sampayo, A. M., Rodríguez-Prieto, M., & Feged-Rivadeneira, A. (2022). A comparative framework to analyze convergence on Twitter electoral conversations. *Scientific Reports*, 12, 19062. https://doi.org/10.1038/s41598-022-21861-6

Data: the sixteen-series Twitter corpus of Cárdenas-Sánchez et al. (2022), made public by its authors, and the GDELT Event Database (Leetaru and Schrodt 2013), accessed through the public BigQuery project `gdelt-bq`.

## License

Code: MIT ([`shape-of-democracy-repo/LICENSE`](shape-of-democracy-repo/LICENSE)). Derived data (aggregates and analysis outputs): CC BY 4.0. Upstream corpora keep their own terms; the Twitter corpus is not redistributed here.

Contact: Alejandro Feged-Rivadeneira, Tecnológico de Monterrey, `alejandrofeged@tec.mx`.

<p><img src="https://raw.githubusercontent.com/alejandrofeged/alejandrofeged/main/assets/remolinos-banda.jpg" alt="" width="100%"></p>
<p align="center">Part of <a href="https://github.com/alejandrofeged">github.com/alejandrofeged</a> · <a href="https://alejandrofeged.netlify.app/">alejandrofeged.netlify.app</a></p>
