# shape-of-democracy

Data, code, and figure sources supporting the manuscript

**Two topological instances of political fragmentation:
multi-pole electoral conversation and asymmetric international cooperation**

submitted to *PNAS Nexus*.

## Repository layout

```
data/
  twitter_elections_monthly.csv       per-election per-month spectral+topological trajectory
                                      (16 elections, 5 monthly windows each)
  layerC_signed_trajectory.csv        GDELT country-country monthly aggregates
                                      (77 months, Jan 2020 to May 2026)
  layerC_spectral_monthly.csv         distance-Laplacian Fiedler bimodality per month

outputs/
  null_config_model.py                configuration-model (degree-preserving) null:
  null_results.json                     10 monthly windows x N=1000 rewirings
  null_summary.py                       plot + table generators
  null_summary_table.csv
  null_summary_plot.png

  spectral_surrogate.py               spectrum-preserving surrogate: regress beta_2
  surrogate_results.json                on the Cardenas-Sanchez trio; find matched pairs

  robustness_results.json             persistence-robustness across integer / weighted / Jaccard

  task3_enp_analysis.py               Laakso-Taagepera effective number correlation
  task3_enp_results.json                against peak beta_2 across the 14 elections

  task7_softpower_correlation.py      Portland Soft Power 30 construct-validation
  task7_softpower_results.json

  weighted_sp_sanity.py               weighted-SP diagnostic (softer transforms)

  regen_fig1.py                       Figure 1 regeneration wrapper

scripts/
  p15_elections_monthly.py            upstream pipeline: mention-graph, spectral trio,
                                      Vietoris-Rips persistent homology per election-month
  p15_networks_skeletons.py           helper functions (mention-graph loader,
                                      top-K LCC extractor, distance matrices)
  p15_story_colombia.py               Figure 1 source (Colombia + Canada 2-skeleton panels)
  robustness_persistence_check.py     persistence-robustness sweep source

queries/
  layerC_country_country.sql          BigQuery SQL producing the GDELT country-country
                                      monthly aggregate from the public gdeltv2.events table

docs/
  ROBUSTNESS_REPORT.md                metric-fragility report (integer vs weighted vs Jaccard)
  CHANGELOG_null_analysis.md          per-window null + surrogate ledger, decision rule

figures/
  twitter_colombia_story.pdf          Figure 1 (Colombia x Canada 2018 vs 2021)
  twitter_monthly.pdf                 Figure 2 (16-election trajectory small-multiples)

manuscript/
  main_pnas.pdf                       submitted manuscript
  cover_letter_pnas.pdf               cover letter
```

## Reproducing the reported analyses

Environment used to produce every reported number:

- Python 3.10.12
- ripser 0.6.14
- networkx 3.4.2
- numpy 2.2.6
- pandas, scipy (recent)

Deterministic seed: `20260710`.

### Null-model paragraph (Section 2.1)

```
python3 outputs/null_config_model.py "Colombia 2018"
python3 outputs/null_config_model.py "Canada 2021"
python3 outputs/null_summary.py
```

Produces `outputs/null_results.json`, `outputs/null_summary_table.csv`,
and `outputs/null_summary_plot.png`. Ten monthly windows, 1000
rewirings each. Reproduces the emp_p and z values cited in the paper.

### Spectrum-preserving surrogate (Section 2.1, intro reference)

```
python3 outputs/spectral_surrogate.py "Colombia 2018"
python3 outputs/spectral_surrogate.py "Canada 2021"
```

Produces `outputs/surrogate_results.json` with R^2, residual sd, and
matched-trio pairs for Colombia m-2 and Canada m-1.

### Twitter 16-election trajectory (Figure 2, Methods)

```
python3 scripts/p15_elections_monthly.py
```

Produces `data/twitter_elections_monthly.csv`.

### Figure 1 regeneration

```
python3 outputs/regen_fig1.py
```

Wrapper that patches the source figure script in place, runs it, and
restores the source. Writes to `figures/twitter_colombia_story.pdf`.

## Data sources

The Twitter corpus used by the Layer A pipeline is the sixteen-election
corpus of Cardenas-Sanchez et al. (2022), which the authors of that
paper made public. The raw CSVs are not redistributed here; see
`scripts/p15_elections_monthly.py` for the expected layout.

The GDELT event data is the public GDELT 2.0 Events database
(Leetaru & Schrodt 2013), accessed via the Google Cloud public
BigQuery dataset `gdelt-bq.gdeltv2.events`. The SQL that produced
the country-country monthly aggregate is in
`queries/layerC_country_country.sql`.

## License

Code: MIT License (see `LICENSE`).
Derived data (aggregates and analysis outputs): CC BY 4.0.
See the individual data-source citations for the terms of the
upstream corpora.

## Citing

If you use this repository, please cite the manuscript.
Bib entry will be updated with the PNAS Nexus DOI upon acceptance.

## Contact

Alejandro Feged-Rivadeneira, Tecnologico de Monterrey,
`alejandrofeged@tec.mx`.
