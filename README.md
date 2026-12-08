# The shape of democracy

**Two topological instances of political fragmentation: multi-pole electoral conversation and asymmetric international cooperation.** Data, code and figure sources for the manuscript submitted to *PNAS Nexus*.

Polarization is usually measured on the 1-skeleton of a network: modularity, global efficiency, the Fiedler value. Those measures cannot see higher-dimensional structure. This project computes Vietoris-Rips persistent homology on electoral conversation networks from sixteen elections and on the GDELT country-to-country event record (January 2020 to May 2026), and asks whether the extra structure is real or an artefact.

How the claim is tested:

- **Degree-preserving null.** Ten monthly windows, 1,000 configuration-model rewirings each.
- **Spectrum-preserving surrogate.** Is the topological signal predictable from the classical spectral trio? Matched pairs say no.
- **Robustness across metrics.** Integer, weighted and Jaccard edge definitions, with a fragility report.
- **Construct validation.** Peak beta-2 against the effective number of parties, and the cooperation layer against an external soft-power index.

## Contents

Everything lives in [`shape-of-democracy-repo/`](shape-of-democracy-repo/), with its own [detailed README](shape-of-democracy-repo/README.md):

- [`scripts/`](shape-of-democracy-repo/scripts/): mention-graph construction, spectral trio and persistent homology per election-month.
- [`outputs/`](shape-of-democracy-repo/outputs/): null models, surrogates, robustness and validation scripts with their results.
- [`queries/`](shape-of-democracy-repo/queries/): BigQuery SQL for the GDELT aggregate.
- [`data/`](shape-of-democracy-repo/data/), [`figures/`](shape-of-democracy-repo/figures/), [`docs/`](shape-of-democracy-repo/docs/) (robustness report and null-analysis ledger).

Python 3.10, ripser, networkx, numpy, pandas, scipy. Deterministic seed `20260710`.

## License

Code MIT; derived data CC BY 4.0. Upstream corpora keep their own terms. The Twitter corpus is from Cárdenas-Sánchez et al. (2022) and is not redistributed here.
