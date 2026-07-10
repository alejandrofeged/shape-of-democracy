"""
Task 7 — Portland Soft Power 30 external anchor.

Portland Soft Power 30 was published annually 2015-2019 by Portland
Communications with Facebook and USC CPD (Portland stopped after the 2019
edition; the successor is Brand Finance's Global Soft Power Index but its
underlying methodology differs). We use the 2019 Portland edition as a
static per-country benchmark.  Country codes ISO-3 alpha-3.

Topological soft-power score per country: total participation count in the
persistent-cycle set of data/layerC_persistent_cycles.csv, summed by
n_months across all cycles the country appears in.  This is the paper's
"soft power = cycle-participation count" candidate operationalisation.

Correlate: Spearman rho on the countries present in both.
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RNG = np.random.default_rng(20260201)

# Portland Soft Power 30, 2019 final edition
# Score values from https://portland-communications.com/publications/a-global-ranking-of-soft-power-2019/
# and the summary reported by USC CPD.  Rank 1 France's score not printed in the summary I fetched;
# we use ranks (higher rank = stronger soft power) not scores for the correlation, since ranks are
# what we can be sure of from the source list.
portland_2019_ranks = {
    "FRA": 1, "GBR": 2, "DEU": 3, "USA": 4, "CAN": 5,
    "AUS": 6, "CHE": 7, "JPN": 8, "SWE": 9, "NLD": 10,
    "DNK": 11, "ITA": 12, "AUT": 13, "ESP": 14, "FIN": 15,
    "NZL": 16, "BEL": 17, "NOR": 18, "IRL": 19, "KOR": 20,
    "SGP": 21, "PRT": 22, "BRA": 23, "POL": 24, "GRC": 25,
    "ISR": 26, "CZE": 27, "TUR": 28, "MEX": 29, "CHN": 30,
}
# Convert rank to "soft power score" for correlation: score = 31 - rank
# (so rank 1 -> score 30, rank 30 -> score 1)
portland_score = {c: 31 - r for c, r in portland_2019_ranks.items()}

# ---- topological soft-power score from persistent cycles
pc = pd.read_csv(
    "/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
    "shape-of-democracy/data/layerC_persistent_cycles.csv"
)
# each row is a cycle with n_months; parse cycle string into country codes
topo = {}
for _, row in pc.iterrows():
    for c in row["cycle"].split("|"):
        topo[c] = topo.get(c, 0) + int(row["n_months"])

# Countries in both sets
both = sorted(set(topo.keys()) & set(portland_score.keys()))
x = np.array([portland_score[c] for c in both])
y = np.array([topo[c] for c in both])
print(f"n countries in both sets: {len(both)}")
tab = pd.DataFrame(dict(
    country=both,
    portland_rank=[portland_2019_ranks[c] for c in both],
    portland_score=[portland_score[c] for c in both],
    topo_cycle_months=[topo[c] for c in both],
)).sort_values("portland_rank")
print(tab.to_string(index=False))

rho, p_asym = spearmanr(x, y)
print(f"\nSpearman ρ (Portland score, topo cycle-months) = {rho:.4f}, "
      f"asymptotic p = {p_asym:.4f}, n = {len(x)}")

# permutation p
n_perms = 10000
r_null = np.zeros(n_perms)
for i in range(n_perms):
    r_null[i], _ = spearmanr(x, RNG.permutation(y))
p_perm = float(np.mean(np.abs(r_null) >= abs(rho)))
print(f"Permutation p (two-sided, {n_perms} perms) = {p_perm:.4f}")

# bootstrap CI on rho
n_boot = 10000
r_boot = np.zeros(n_boot)
for i in range(n_boot):
    idx = RNG.integers(0, len(x), len(x))
    if np.unique(idx).size < 3:
        r_boot[i] = np.nan
        continue
    r_i, _ = spearmanr(x[idx], y[idx])
    r_boot[i] = r_i
r_boot = r_boot[np.isfinite(r_boot)]
lo, hi = np.percentile(r_boot, [2.5, 97.5])
print(f"Bootstrap 95% CI (percentile, {r_boot.size} usable resamples) = "
      f"[{lo:.4f}, {hi:.4f}]")

# also correlate: total months in top-25 cycles ONLY
pc25 = pc.head(25)
topo25 = {}
for _, row in pc25.iterrows():
    for c in row["cycle"].split("|"):
        topo25[c] = topo25.get(c, 0) + int(row["n_months"])
both25 = sorted(set(topo25.keys()) & set(portland_score.keys()))
x25 = np.array([portland_score[c] for c in both25])
y25 = np.array([topo25[c] for c in both25])
rho25, p25 = spearmanr(x25, y25)
print(f"\nTop-25-cycles only: Spearman ρ = {rho25:.4f}, p_asym = {p25:.4f}, n = {len(x25)}")

result = dict(
    portland_index_source="https://portland-communications.com/publications/a-global-ranking-of-soft-power-2019/",
    n=int(len(x)),
    spearman_rho=float(rho),
    asymptotic_p=float(p_asym),
    permutation_p=float(p_perm),
    bootstrap_ci_low=float(lo),
    bootstrap_ci_high=float(hi),
    top25_only=dict(n=int(len(x25)), spearman_rho=float(rho25), p=float(p25)),
    per_country_table=tab.to_dict(orient="records"),
)
with open("/sessions/practical-zealous-gates/mnt/outputs/task7_softpower_results.json", "w") as f:
    json.dump(result, f, indent=2)
print("\nWrote /outputs/task7_softpower_results.json")
