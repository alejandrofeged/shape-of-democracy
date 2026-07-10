# Persistence-robustness check on the β₂ electoral signal

**Deliverable requested by the run-book of 2026-07-09.**
Environment: Python 3.10.12, ripser 0.6.14, networkx 3.4.2, numpy 2.2.6.
Seed 20260710. Batched single-pass loader used throughout (matches CSV
byte-for-byte). Scripts: `robustness_persistence_check.py`. Data:
`robustness_results.json`, `robustness_table.csv`, per-graph distance
matrices `robustness_D_*.npy`. Overlaid diagrams: `robustness_diagrams.png`.

## Verdict (one paragraph, 195 words)

**FRAGILE.** The Colombia > Canada β₂ separation depends on which
metric measures distance between users. Under the paper's integer
shortest-path metric, Colombia m-2 β₂ = 57 versus Canada m-2 β₂ = 0
looks like a clean K₄ / K₃ contrast, but every H₂ bar has persistence
exactly 1 and the difference is a count of empty-tetrahedral-shell
clique boundaries at a single filtration scale. Under weighted
shortest-path (edge distance = 1 / weight), all four graphs have
β₂ = 0: the metric compresses hub-connected users so tightly that no
persistent H₂ features survive at any scale. Under Jaccard distance
on shared interlocutors, the ordinal Colombia > Canada relation is
preserved (Colombia m-2 β₂ = 12, Colombia m-1 β₂ = 6, Canada m-2
β₂ = 4, Canada m-1 β₂ = 1), but lifetimes are on the order 0.006 to
0.017, i.e. bars sit almost on the diagonal, and the K₃-vs-K₄ binary
contrast collapses because Canada also has β₂ > 0 under Jaccard. At
half the maximum lifetime, the Jaccard counts give Colombia m-2 = 6,
Colombia m-1 = 5, Canada m-2 = 2, Canada m-1 = 1: ordering preserved,
separation shrunk. The paper's specific "K₃ Canada versus K₄ Colombia"
claim is a property of the integer metric; the general "Colombia
higher-order structure exceeds Canada's" holds only under Jaccard,
not under weighted shortest-path.

## Results table

| Graph | Metric | β₂ raw | max life | median life | τ=0 | τ=0.05 | τ=0.1 | τ=0.25 | τ=0.5 | τ=median |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Colombia m-2 | integer_SP | 57 | 1.000 | 1.000 | 57 | 57 | 57 | 57 | 57 | 57 |
| Colombia m-2 | weighted_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Colombia m-2 | jaccard | 12 | 0.017 | 0.009 | 12 | 12 | 12 | 10 | 6 | 6 |
| Colombia m-1 | integer_SP | 28 | 1.000 | 1.000 | 28 | 28 | 28 | 28 | 28 | 28 |
| Colombia m-1 | weighted_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Colombia m-1 | jaccard | 6 | 0.013 | 0.010 | 6 | 6 | 6 | 5 | 5 | 3 |
| Canada m-1 | integer_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Canada m-1 | weighted_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Canada m-1 | jaccard | 1 | 0.006 | 0.006 | 1 | 1 | 1 | 1 | 1 | 1 |
| Canada m-2 | integer_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Canada m-2 | weighted_SP | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Canada m-2 | jaccard | 4 | 0.015 | 0.008 | 4 | 4 | 3 | 2 | 2 | 2 |

Thresholds τ are on lifetimes normalised by the max H₂ lifetime within
each metric-and-graph cell so that τ = 0.5 always means "at least half
the longest lifetime observed in that cell". Under integer SP every
bar has the same lifetime, so all normalised bars are at τ = 1 and
the count does not shrink with τ.

## What each metric measures

**Integer shortest-path.** Distance is the graph-hop count.
Vietoris-Rips at filtration scale ε retains all pairs at distance
≤ ε. Because distances are integers, the filtration is a step
function with jumps at ε = 1, 2, 3, .... The paper's β₂ = 57 for
Colombia m-2 is the count of hollow tetrahedral shells present at
ε = 1, all of which fill in at ε = 2. No H₂ feature survives past
ε = 2. This is not a bug in the pipeline, it is the natural
behaviour of ripser on an integer metric.

**Weighted shortest-path.** Distance is the sum of `1/w` along the
shortest path, where `w = RT + fav` of the mentioning tweet.
High-weight edges (viral mentions) become tiny distances, so the
mention-graph metric is dominated by a few very short edges and
distances between hub users are compressed toward zero. Triangles
close very early in the filtration and are almost immediately
filled in by tetrahedra; no persistent H₂ features form on any of
the four graphs.

**Jaccard on shared neighbours.** Distance is
`1 − |N(u) ∩ N(v)| / |N(u) ∪ N(v)|` on the full-graph neighbourhoods.
This measures similarity of interlocutor sets. Bars are born and
die in a narrow range around Jaccard ≈ 0.7 to 0.9, with lifetimes
0.006 to 0.017. All four graphs show at least one bar; Colombia
carries more bars than Canada.

## Interpretation of Jaccard's near-diagonal bars

Under Jaccard the H₂ bars sit almost on the persistence diagram's
diagonal: births around 0.8 and deaths shortly after. This means
that in Jaccard-space, once three or four accounts share a
threshold of interlocutor overlap, the interior 3-simplex closes
almost immediately. The bars are real but they are barely
distinguishable from noise on a persistence-diagram bottleneck
distance. The ordinal Colombia > Canada in bar count is
consistent with more diverse coalition-camps in Colombia's
mention-graph than in Canada's, but the effect is small in
absolute terms.

## What the paper should say

The clean "K₄ = Colombia, K₃ = Canada" binary claim in §2.1 is a
statement about the integer-shortest-path metric specifically, at
filtration scale ε = 1. It should be reported as such rather than
as a general topological property of the mention-graphs. Under a
Jaccard metric the ordinal comparison still favours Colombia, but
the K₃-vs-K₄ dichotomy does not hold: Canada has β₂ > 0 too, and
Colombia's separation shrinks from a 57-versus-0 gap to a 12-versus-4
gap on very short-lived bars. Under a weighted shortest-path metric
the signal disappears entirely.

## Recommendation

- Change abstract, significance box, and §2.1 body from "K₃ / K₄
  contrast" (a binary about integer-metric ε=1 shells) to a
  quantitative "Colombia's mention-graph carries more higher-order
  interaction structure than Canada's, in a way that persists across
  the integer shortest-path and Jaccard metrics but not under
  weighted shortest-path."
- Report the raw integer-metric β₂ values as descriptive statistics
  of the ε=1 complex.
- Do NOT claim the K₃/K₄ contrast is a robust topological signature
  of political fragmentation. The signature is metric-dependent
  and, on the current corpus, is essentially a count of
  clique-boundary shells rather than a persistent higher-dimensional
  cavity.
