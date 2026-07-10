"""
Persistence-robustness check for the Colombia vs Canada β_2 signal.

Question: is the Colombia > Canada β_2 separation a robust topological
feature, or an artifact of the integer shortest-path metric where every
H_2 bar has persistence exactly 1?

Three metrics on the top-55-by-degree LCC of each monthly mention-graph:
  A. Integer shortest-path (baseline; expect all persistence=1 bars)
  B. Weighted shortest-path with edge distance = 1 / weight
  C. Jaccard distance on shared interlocutors (full-graph neighbours)

For each metric x graph, run ripser maxdim=2 with NO thresh cap (well,
thresh set high enough to not truncate any birth or death), then report
the full H_2 persistence diagram and sweep τ ∈ {0, 0.05, 0.1, 0.25, 0.5,
median lifetime} on max-normalised lifetimes.
"""
import os
import re
import json
import time
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
import networkx as nx
from ripser import ripser
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

print("=== ENVIRONMENT ===")
import ripser as _rp
print(f"python:   {sys.version.split()[0]}")
print(f"ripser:   {_rp.__version__}")
print(f"networkx: {nx.__version__}")
print(f"numpy:    {np.__version__}")
print()

SEED = 20260710
np.random.seed(SEED)

import importlib.util
P15_PATH = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
            "Claude-tda-mapper-genetics/figures/validation/p15_elections_monthly.py")
spec = importlib.util.spec_from_file_location("p15", P15_PATH)
p15 = importlib.util.module_from_spec(spec)
try:
    spec.loader.exec_module(p15)
except FileNotFoundError:
    pass

BASE = ("/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
        "Claude-tda-mapper-genetics/topological-evolution/data/correcciones/"
        "Correcciones 2022/Datos elecciones")


# ---------------------------------------------------------------------------
# Data loading (batched, single-pass, matches CSV byte-for-byte)
# ---------------------------------------------------------------------------
def load_all_months(election, n_months=5):
    path = f"{BASE}/{election}.csv"
    ed = pd.to_datetime(p15.ELECTION_DATES[election])
    boundaries = {m: (ed - pd.DateOffset(months=m),
                      ed - pd.DateOffset(months=m - 1))
                  for m in range(1, n_months + 1)}
    per_month = {m: [] for m in boundaries}
    earliest = boundaries[n_months][0]
    fsize = os.path.getsize(path)
    nrows = 4_500_000 if fsize > 2.5e9 else None
    reader = pd.read_csv(
        path, chunksize=200_000, low_memory=False, on_bad_lines="skip",
        usecols=["Author Name", "Date", "Text", "Retweets", "Favorites"],
        nrows=nrows,
    )
    for chunk in reader:
        chunk["Date"] = pd.to_datetime(chunk["Date"], errors="coerce")
        chunk = chunk.dropna(subset=["Date"])
        if len(chunk) and chunk["Date"].max() < earliest:
            break
        for m, (s, e) in boundaries.items():
            mask = (chunk["Date"] >= s) & (chunk["Date"] < e)
            if mask.any():
                per_month[m].append(chunk[mask])
    return {m: pd.concat(cs, ignore_index=True) if cs else pd.DataFrame()
            for m, cs in per_month.items()}


def build_graph_and_lcc(df):
    """Build p15 mention-graph and extract top-55-by-degree LCC. Also return
    the full graph so we can compute Jaccard on the full neighbourhoods."""
    if len(df) > 30_000:
        df = df.sample(30_000, random_state=7)
    G = p15.build_mention_graph(df, top_n=250)
    if G.number_of_nodes() < 4:
        return None, None
    deg = sorted(G.degree(), key=lambda x: -x[1])
    top = [u for u, _ in deg[:55]]
    Gs = G.subgraph(top).copy()
    comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
    Gs = Gs.subgraph(comps[0]).copy() if comps else Gs
    return G, Gs


# ---------------------------------------------------------------------------
# Distance matrices
# ---------------------------------------------------------------------------
def integer_sp(Gs):
    n = Gs.number_of_nodes()
    D = np.full((n, n), np.inf, dtype=np.float32)
    np.fill_diagonal(D, 0.0)
    idx = {u: i for i, u in enumerate(Gs.nodes())}
    for u, dd in dict(nx.all_pairs_shortest_path_length(Gs)).items():
        for v, dist in dd.items():
            D[idx[u], idx[v]] = dist
    if np.isinf(D).any() and (D < np.inf).any():
        D[np.isinf(D)] = D[D < np.inf].max() * 2
    elif np.isinf(D).any():
        D[np.isinf(D)] = 2.0
    return D


def weighted_sp(Gs):
    """Edge distance = 1 / (RT+fav weight). Weighted shortest paths."""
    H = Gs.copy()
    for u, v, data in H.edges(data=True):
        w = data.get("weight", 1.0)
        # If weights are ever <= 0, guard:
        data["_d"] = 1.0 / max(float(w), 1e-9)
    n = H.number_of_nodes()
    D = np.full((n, n), np.inf, dtype=np.float64)
    np.fill_diagonal(D, 0.0)
    idx = {u: i for i, u in enumerate(H.nodes())}
    for u, dd in dict(nx.all_pairs_dijkstra_path_length(H, weight="_d")).items():
        for v, dist in dd.items():
            D[idx[u], idx[v]] = dist
    if np.isinf(D).any() and (D < np.inf).any():
        D[np.isinf(D)] = D[D < np.inf].max() * 2
    elif np.isinf(D).any():
        D[np.isinf(D)] = 1.0
    return D.astype(np.float32)


def jaccard_from_full(G_full, Gs):
    """d(u, v) = 1 - |N(u) ∩ N(v)| / |N(u) ∪ N(v)|, with N taken on the full
    mention-graph (so users outside the top-55 also enter the neighbourhood
    calculation)."""
    nodes = list(Gs.nodes())
    n = len(nodes)
    D = np.ones((n, n), dtype=np.float64)
    np.fill_diagonal(D, 0.0)
    neigh = {u: set(G_full.neighbors(u)) for u in nodes}
    for i, u in enumerate(nodes):
        for j, v in enumerate(nodes):
            if j <= i:
                continue
            a = neigh[u]
            b = neigh[v]
            union = a | b
            if len(union) == 0:
                d = 1.0
            else:
                inter = len(a & b)
                d = 1.0 - inter / len(union)
            D[i, j] = d
            D[j, i] = d
    return D.astype(np.float32)


# ---------------------------------------------------------------------------
# ripser wrapper with big-enough thresh so every death is captured
# ---------------------------------------------------------------------------
def ripser_full(D):
    """Set thresh to slightly above the max distance so ripser captures
    all finite deaths (rather than truncating some at the 70th percentile,
    which is what the paper's pipeline does)."""
    max_d = float(D.max()) if D.size > 0 else 1.0
    r = ripser(D, distance_matrix=True, maxdim=2, thresh=max_d + 1e-3)
    return r


def summarise_h2(dgm2):
    if dgm2.shape[0] == 0:
        return dict(n_bars=0, max_life=0.0, median_life=0.0,
                    lifetimes=[], births=[], deaths=[])
    persistence = dgm2[:, 1] - dgm2[:, 0]
    finite = np.isfinite(persistence)
    lifetimes = persistence[finite]
    if lifetimes.size == 0:
        return dict(n_bars=int(dgm2.shape[0]), max_life=float("inf"),
                    median_life=float("inf"),
                    lifetimes=[], births=[], deaths=[])
    return dict(
        n_bars=int(dgm2.shape[0]),
        n_finite=int(finite.sum()),
        n_infinite=int((~finite).sum()),
        max_life=float(lifetimes.max()),
        median_life=float(np.median(lifetimes)),
        mean_life=float(lifetimes.mean()),
        lifetimes=[float(x) for x in lifetimes],
        births=[float(x) for x in dgm2[finite, 0]],
        deaths=[float(x) for x in dgm2[finite, 1]],
    )


def count_at_thresholds(lifetimes_arr, thresholds):
    """Normalize lifetimes by their max (>0), then count how many
    exceed each threshold."""
    if lifetimes_arr.size == 0 or lifetimes_arr.max() == 0:
        return {f"tau={t}": 0 for t in thresholds}
    norm = lifetimes_arr / lifetimes_arr.max()
    return {f"tau={t}": int((norm >= t).sum()) for t in thresholds}


# ---------------------------------------------------------------------------
# Main run
# ---------------------------------------------------------------------------
targets = [
    ("Colombia 2018", 2, "Colombia m-2 (paper peak)"),
    ("Colombia 2018", 1, "Colombia m-1"),
    ("Canada 2021", 1, "Canada m-1"),
    ("Canada 2021", 2, "Canada m-2"),
]

# Load
loaded = {}
for elec in ["Colombia 2018", "Canada 2021"]:
    t0 = time.time()
    print(f"loading {elec} in a single pass...")
    loaded[elec] = load_all_months(elec)
    print(f"  done in {time.time() - t0:.1f}s")
print()

results = {}
thresholds_extra = [0.0, 0.05, 0.1, 0.25, 0.5]

for elec, m, label in targets:
    print(f"\n{'='*72}\n{label}  (election={elec}, month_before={m})\n{'='*72}")
    df = loaded[elec][m]
    G_full, Gs = build_graph_and_lcc(df)
    if Gs is None or Gs.number_of_nodes() < 4:
        results[label] = dict(error="graph too small")
        continue
    print(f"  full G: |V|={G_full.number_of_nodes()}, |E|={G_full.number_of_edges()}")
    print(f"  top-55 LCC: |V|={Gs.number_of_nodes()}, |E|={Gs.number_of_edges()}")

    entry = dict(election=elec, month_before=m,
                 full_V=G_full.number_of_nodes(),
                 full_E=G_full.number_of_edges(),
                 lcc_V=Gs.number_of_nodes(),
                 lcc_E=Gs.number_of_edges())

    for metric_name, D_fn in [
        ("integer_SP", lambda: integer_sp(Gs)),
        ("weighted_SP", lambda: weighted_sp(Gs)),
        ("jaccard", lambda: jaccard_from_full(G_full, Gs)),
    ]:
        D = D_fn()
        # save distance matrix
        np.save(f"/sessions/practical-zealous-gates/mnt/outputs/robustness_D_{label.replace(' ', '_').replace('-', 'm')}_{metric_name}.npy", D)
        off = D[np.triu_indices(D.shape[0], k=1)]
        r = ripser_full(D)
        dgm2 = r["dgms"][2]
        summ = summarise_h2(dgm2)
        # normalised threshold counts
        lifetimes_arr = np.array(summ["lifetimes"])
        t_norm_counts = count_at_thresholds(lifetimes_arr, thresholds_extra)
        # also record median-lifetime threshold
        if lifetimes_arr.size > 0 and lifetimes_arr.max() > 0:
            med = float(np.median(lifetimes_arr) / lifetimes_arr.max())
        else:
            med = 0.0
        t_norm_counts[f"tau=median({med:.3f})"] = int(
            (lifetimes_arr / max(lifetimes_arr.max(), 1e-12) >= med).sum()
        ) if lifetimes_arr.size > 0 else 0

        print(f"  [{metric_name}] D range=[{off.min():.4g}, {off.max():.4g}] "
              f"β_2={summ['n_bars']} max_life={summ['max_life']:.4g} "
              f"median_life={summ['median_life']:.4g}")
        for k, v in t_norm_counts.items():
            print(f"      {k}: β_2={v}")

        entry[metric_name] = dict(
            distance_range=[float(off.min()), float(off.max())],
            **summ,
            thresholded_counts=t_norm_counts,
        )
    results[label] = entry

# save
with open("/sessions/practical-zealous-gates/mnt/outputs/robustness_results.json", "w") as f:
    json.dump(results, f, indent=2)

# Table export
rows = []
for label, r in results.items():
    if "error" in r:
        continue
    for metric in ["integer_SP", "weighted_SP", "jaccard"]:
        row = dict(graph=label, metric=metric,
                   beta2_raw=r[metric]["n_bars"],
                   max_life=r[metric]["max_life"],
                   median_life=r[metric]["median_life"])
        for k, v in r[metric]["thresholded_counts"].items():
            row[k] = v
        rows.append(row)
df_out = pd.DataFrame(rows)
df_out.to_csv("/sessions/practical-zealous-gates/mnt/outputs/robustness_table.csv", index=False)

print("\n\n=== SUMMARY TABLE ===")
print(df_out.to_string(index=False))

# --- Overlaid persistence diagrams ---
metric_configs = [
    ("integer_SP", "Integer shortest-path (baseline)"),
    ("weighted_SP", "Weighted shortest-path (1/weight)"),
    ("jaccard", "Jaccard on shared neighbours"),
]
fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
colours = {"Colombia m-2 (paper peak)": "#d62728",
           "Colombia m-1": "#ff9999",
           "Canada m-1": "#1d428e",
           "Canada m-2": "#88b0e0"}
for ax, (metric, title) in zip(axes, metric_configs):
    for label, r in results.items():
        if "error" in r or metric not in r:
            continue
        births = r[metric]["births"]
        deaths = r[metric]["deaths"]
        ax.scatter(births, deaths, s=30, alpha=0.6, edgecolor="k", lw=0.4,
                   color=colours[label], label=f"{label} (n={len(births)})")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("birth")
    ax.set_ylabel("death")
    ax.plot([0, 10], [0, 10], "k-", lw=0.5, alpha=0.5)  # diagonal
    ax.legend(fontsize=7, loc="lower right")
    ax.grid(alpha=0.2)
plt.suptitle("H_2 persistence diagrams: Colombia 2018 vs Canada 2021 on the top-55 LCC",
             fontsize=12, y=1.01)
plt.tight_layout()
plt.savefig("/sessions/practical-zealous-gates/mnt/outputs/robustness_diagrams.png",
            dpi=180, bbox_inches="tight")
print("\n→ /outputs/robustness_diagrams.png")
print("→ /outputs/robustness_results.json")
print("→ /outputs/robustness_table.csv")
