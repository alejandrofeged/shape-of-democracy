"""
Sanity check on the weighted-SP β_2 = 0 result.

Per graph (Colombia m-2, m-1; Canada m-2, m-1):
  1. Distance-matrix stats under weighted SP with edge d = 1/w
     (min, median, max, fraction of pairs at max distance).
  2. Confirm ripser was called with NO 70th-percentile thresh cap
     (thresh = max_finite_distance + tiny epsilon).
  3. Full Betti profile: H_0 merge sequence (points-alive-vs-epsilon
     jumps), H_1 bar count, H_2 bar count. Whether H_0 collapses to 1
     at very small epsilon (hub-compression pathology) or stays
     spread out (normal filtration).
  4. Re-run with two softer transforms of the same edge weights:
       (a) d = 1 / log(1 + w)
       (b) d = max_w / w   (unit-normalised: strongest edge has d = 1)
     Report full H_2 diagrams and lifetimes.
Verdict REAL or PATHOLOGY.
"""
import os
import re
import json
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

np.random.seed(20260710)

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


def build_and_lcc(df):
    if len(df) > 30_000:
        df = df.sample(30_000, random_state=7)
    G = p15.build_mention_graph(df, top_n=250)
    deg = sorted(G.degree(), key=lambda x: -x[1])
    top = [u for u, _ in deg[:55]]
    Gs = G.subgraph(top).copy()
    comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
    Gs = Gs.subgraph(comps[0]).copy() if comps else Gs
    return G, Gs


def dijkstra_matrix(Gs, edge_dist_attr):
    n = Gs.number_of_nodes()
    idx = {u: i for i, u in enumerate(Gs.nodes())}
    D = np.full((n, n), np.inf, dtype=np.float64)
    np.fill_diagonal(D, 0.0)
    paths = dict(nx.all_pairs_dijkstra_path_length(Gs, weight=edge_dist_attr))
    for u, dd in paths.items():
        for v, dist in dd.items():
            D[idx[u], idx[v]] = dist
    if np.isinf(D).any() and (D < np.inf).any():
        D[np.isinf(D)] = D[D < np.inf].max() * 2
    elif np.isinf(D).any():
        D[np.isinf(D)] = 1.0
    return D.astype(np.float32)


def summarise_dgm(dgm):
    if dgm.shape[0] == 0:
        return dict(n=0, max_life=0.0, median_life=0.0, lifetimes=[])
    life = dgm[:, 1] - dgm[:, 0]
    finite = np.isfinite(life)
    if not finite.any():
        return dict(n=int(dgm.shape[0]),
                    n_finite=0, n_infinite=int((~finite).sum()),
                    max_life=float("inf"), median_life=float("inf"),
                    lifetimes=[])
    life_f = life[finite]
    return dict(
        n=int(dgm.shape[0]),
        n_finite=int(finite.sum()),
        n_infinite=int((~finite).sum()),
        max_life=float(life_f.max()),
        median_life=float(np.median(life_f)),
        mean_life=float(life_f.mean()),
        lifetimes=[float(x) for x in life_f],
    )


def h0_merge_summary(dgm0, n_nodes):
    """H_0 = component-merge history. len(dgm0) = n_nodes; deaths
    are the epsilons at which components merge. Return the sorted
    death sequence (excluding the immortal ∞ bar) and the
    epsilon at which the number of alive components drops from
    n_nodes to 1."""
    if dgm0.shape[0] == 0:
        return dict(n_bars=0, first_merge=None, last_merge=None,
                    epsilon_to_one_component=None)
    deaths = dgm0[:, 1]
    finite = deaths[np.isfinite(deaths)]
    finite = np.sort(finite)
    if finite.size == 0:
        return dict(n_bars=int(dgm0.shape[0]),
                    first_merge=None, last_merge=None,
                    epsilon_to_one_component=None)
    return dict(
        n_bars=int(dgm0.shape[0]),
        first_merge=float(finite[0]),
        median_merge=float(np.median(finite)),
        last_merge=float(finite[-1]),
        epsilon_to_one_component=float(finite[-1]),
    )


def full_diagnose(Gs, tag, weight_transform_name, edge_dist_setter):
    """edge_dist_setter(G) mutates G in-place, setting edge attr '_d' to
    the transformed distance."""
    H = Gs.copy()
    weights = np.array([data.get("weight", 1.0) for u, v, data in H.edges(data=True)])
    print(f"\n[{tag}] edge weights: min={weights.min():.3g}, "
          f"median={np.median(weights):.3g}, max={weights.max():.3g}, "
          f"n_edges={len(weights)}")
    edge_dist_setter(H)
    edists = np.array([data["_d"] for u, v, data in H.edges(data=True)])
    print(f"[{tag}] edge distances ({weight_transform_name}): "
          f"min={edists.min():.4g}, median={np.median(edists):.4g}, "
          f"max={edists.max():.4g}")

    D = dijkstra_matrix(H, "_d")
    off = D[np.triu_indices(D.shape[0], k=1)]
    max_finite = float(off.max())
    frac_at_max = float((np.isclose(off, off.max())).mean())
    print(f"[{tag}] full D stats: min={off.min():.4g}, "
          f"med={np.median(off):.4g}, max={off.max():.4g}, "
          f"pair count at max = {frac_at_max*100:.2f}%")

    # Ripser with NO thresh cap (set thresh = max_finite + epsilon)
    thresh = max_finite + max(max_finite * 1e-3, 1e-6)
    print(f"[{tag}] ripser thresh set to {thresh:.4g} (NOT 70th-percentile)")
    r = ripser(D, distance_matrix=True, maxdim=2, thresh=thresh)
    dgm0, dgm1, dgm2 = r["dgms"][0], r["dgms"][1], r["dgms"][2]
    h0 = h0_merge_summary(dgm0, D.shape[0])
    h1 = summarise_dgm(dgm1)
    h2 = summarise_dgm(dgm2)
    print(f"[{tag}] H_0: {h0}")
    print(f"[{tag}] H_1: n={h1['n']}, max_life={h1['max_life']:.4g}, "
          f"median_life={h1['median_life']:.4g}")
    print(f"[{tag}] H_2: n={h2['n']}, max_life={h2['max_life']:.4g}, "
          f"median_life={h2['median_life']:.4g}")
    if h2["lifetimes"]:
        print(f"[{tag}] H_2 top-5 lifetimes: "
              f"{sorted(h2['lifetimes'], reverse=True)[:5]}")

    return dict(
        tag=tag,
        weight_transform=weight_transform_name,
        edge_stats=dict(min=float(edists.min()),
                        median=float(np.median(edists)),
                        max=float(edists.max()),
                        n_edges=int(len(edists))),
        D_stats=dict(min=float(off.min()),
                     median=float(np.median(off)),
                     max=float(off.max()),
                     frac_at_max=float(frac_at_max)),
        thresh_used=float(thresh),
        h0=h0, h1=h1, h2=h2,
    )


# --- transforms ---
def set_dist_inverse(G):
    for u, v, data in G.edges(data=True):
        w = data.get("weight", 1.0)
        data["_d"] = 1.0 / max(float(w), 1e-9)


def set_dist_inv_log(G):
    for u, v, data in G.edges(data=True):
        w = data.get("weight", 1.0)
        data["_d"] = 1.0 / np.log1p(max(float(w), 0.0))


def set_dist_maxw_over_w(G):
    max_w = max((data.get("weight", 1.0) for _, _, data in G.edges(data=True)),
                default=1.0)
    for u, v, data in G.edges(data=True):
        w = data.get("weight", 1.0)
        data["_d"] = max_w / max(float(w), 1e-9)


# --- run ---
targets = [
    ("Colombia 2018", 2, "Colombia m-2"),
    ("Colombia 2018", 1, "Colombia m-1"),
    ("Canada 2021", 1, "Canada m-1"),
    ("Canada 2021", 2, "Canada m-2"),
]

results = {}

for election in ["Colombia 2018", "Canada 2021"]:
    print(f"\n=== loading {election} (single-pass batched loader) ===")
    all_m = load_all_months(election)
    for elec, m, label in [t for t in targets if t[0] == election]:
        df = all_m[m]
        G_full, Gs = build_and_lcc(df)
        print(f"\n{'='*72}\n{label}\n{'='*72}")
        print(f"full G: |V|={G_full.number_of_nodes()}, |E|={G_full.number_of_edges()}")
        print(f"top-55 LCC: |V|={Gs.number_of_nodes()}, |E|={Gs.number_of_edges()}")

        entry = {"election": election, "month_before": m,
                 "lcc_V": Gs.number_of_nodes(), "lcc_E": Gs.number_of_edges()}

        for tname, setter in [
            ("1/w (inverse)", set_dist_inverse),
            ("1/log(1+w)", set_dist_inv_log),
            ("max_w / w (unit-norm)", set_dist_maxw_over_w),
        ]:
            entry[tname] = full_diagnose(Gs, label, tname, setter)
        results[label] = entry

with open("/sessions/practical-zealous-gates/mnt/outputs/weighted_sp_sanity_results.json", "w") as f:
    json.dump(results, f, indent=2)

# concise summary
print("\n\n=== SUMMARY (H_2 across transforms) ===")
print(f"{'graph':<16} {'transform':<24} {'H2 count':>10} "
      f"{'max_life':>10} {'H0 last merge':>14}")
for label, r in results.items():
    for tname in ["1/w (inverse)", "1/log(1+w)", "max_w / w (unit-norm)"]:
        h2 = r[tname]["h2"]
        h0 = r[tname]["h0"]
        merge = h0.get("epsilon_to_one_component")
        print(f"{label:<16} {tname:<24} {h2['n']:>10d} "
              f"{h2['max_life']:>10.4g} "
              f"{(merge if merge is not None else 0):>14.4g}")
print("\nWrote /outputs/weighted_sp_sanity_results.json")
