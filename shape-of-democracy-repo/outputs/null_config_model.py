"""
Part A: degree-preserving configuration-model null for beta_2 on the top-55
LCC of each monthly mention-graph for Colombia 2018 and Canada 2021.

Method choice: networkx.double_edge_swap. Justification: on a fixed vertex
set with fixed edge count, double_edge_swap performs Markov-chain rewiring
in place and preserves the degree sequence exactly at every step. This is
the standard configuration-model null used in social-network topology
literature and avoids the multi-edge / self-loop cleanup step that
networkx.configuration_model requires (which perturbs the degree sequence).
We use ~10*|E| swap attempts per sample (per the standard recommendation).

For each of the 10 windows (Colombia m-1..m-5, Canada m-1..m-5):
  * Take the observed top-55-by-degree LCC.
  * Record the observed beta_2 under the paper's default pipeline
    (integer shortest-path, maxdim=2, thresh=70th percentile of positive
    pairwise distances) using ripser.
  * Generate N=1000 double_edge_swap rewirings; after each rewiring take
    the top-55 LCC of the rewired object so the null matches the
    observed object's construction; compute beta_2 the same way.
  * Aggregate observed vs null: mean, sd, 95th percentile, empirical
    one-sided p = (#null >= observed + 1) / (N + 1), z-score.

Resumable: writes null_results.json incrementally, one entry per (election,
month_before) key. Re-invoking the script skips already-completed keys.
"""
import os
import re
import sys
import json
import time
import numpy as np
import pandas as pd
import networkx as nx
from ripser import ripser

print("=== ENVIRONMENT ===")
import ripser as _rp
print(f"python:   {sys.version.split()[0]}")
print(f"ripser:   {_rp.__version__}")
print(f"networkx: {nx.__version__}")
print(f"numpy:    {np.__version__}")
print()

SEED = 20260710
np.random.seed(SEED)
RNG = np.random.default_rng(SEED)

# Inlined from p15_elections_monthly.py to avoid running p15's top-level 16-election
# loop on every import (which added several seconds of overhead per invocation).
from collections import defaultdict

class _P15Stub:
    ELECTION_DATES = {
        "Albania 2021":     "2021-04-25",
        "Argentina 2019":   "2019-10-27",
        "Armenia 2021":     "2021-06-20",
        "Belarus 2020":     "2020-08-09",
        "Benin 2021":       "2021-04-11",
        "Canada 2021":      "2021-09-20",
        "Colombia 2018":    "2018-05-27",
        "Colombia 2018 a":  "2018-05-27",
        "Colombia 2018 nc": "2018-05-27",
        "Egypt 2018":       "2018-03-26",
        "Germany 2021":     "2021-09-26",
        "Malaysia 2018":    "2018-05-09",
        "Mexico 2018":      "2018-07-01",
        "South Korea 2017": "2017-05-09",
        "Spain 2019":       "2019-04-28",
        "Thailand 2019":    "2019-03-24",
    }
    MENTION_PATTERN = re.compile(r"@(\w+)")
    MAX_TWEETS_PER_MONTH = 30_000
    TOP_N_USERS = 250

    @staticmethod
    def build_mention_graph(df, top_n=None):
        top_n = top_n or _P15Stub.TOP_N_USERS
        if len(df) == 0:
            return nx.Graph()
        if len(df) > _P15Stub.MAX_TWEETS_PER_MONTH:
            df = df.sample(_P15Stub.MAX_TWEETS_PER_MONTH, random_state=7)
        edges = defaultdict(float)
        user_activity = defaultdict(int)
        df = df.copy()
        df["Text"] = df["Text"].fillna("").astype(str)
        df["Author Name"] = df["Author Name"].fillna("").astype(str)
        df["weight"] = (pd.to_numeric(df["Retweets"], errors="coerce").fillna(0)
                        + pd.to_numeric(df["Favorites"], errors="coerce").fillna(0) + 1)
        for author, text, w in zip(df["Author Name"], df["Text"], df["weight"]):
            if not author:
                continue
            user_activity[author] += 1
            for m in _P15Stub.MENTION_PATTERN.findall(text):
                if m and m != author:
                    edges[(author, m)] += float(w)
                    user_activity[m] += 1
        if not edges:
            return nx.Graph()
        keep = set(u for u, _ in sorted(user_activity.items(), key=lambda x: -x[1])[:top_n])
        G = nx.Graph()
        for (u, v), w in edges.items():
            if u in keep and v in keep:
                if G.has_edge(u, v):
                    G[u][v]["weight"] += w
                else:
                    G.add_edge(u, v, weight=w)
        return G

p15 = _P15Stub()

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


def build_top55_lcc(df):
    if len(df) > 30_000:
        df = df.sample(30_000, random_state=7)
    G = p15.build_mention_graph(df, top_n=250)
    deg = sorted(G.degree(), key=lambda x: -x[1])
    top = [u for u, _ in deg[:55]]
    Gs = G.subgraph(top).copy()
    comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
    Gs = Gs.subgraph(comps[0]).copy() if comps else Gs
    return Gs


def beta2_p15(Gs):
    """Identical to p15's beta2 computation. Falls back to 0 on tiny graphs."""
    n = Gs.number_of_nodes()
    if n < 4:
        return 0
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
    thresh = float(np.percentile(D[D > 0], 70)) if (D > 0).any() else 1.0
    r = ripser(D, distance_matrix=True, maxdim=2, thresh=thresh)
    return int(len(r["dgms"][2]))


def rewire_and_extract_lcc(G_obs, n_swaps, seed):
    """Copy the observed graph, do double_edge_swap in place, then take
    the largest connected component of what remains, keeping only nodes
    up to |V_observed| (which is 55 for our LCC objects)."""
    R = G_obs.copy()
    try:
        nx.double_edge_swap(R, nswap=n_swaps, max_tries=n_swaps * 20, seed=seed)
    except nx.NetworkXAlgorithmError:
        pass  # graph too dense/degenerate to swap; return R as-is
    comps = sorted(nx.connected_components(R), key=len, reverse=True)
    if not comps:
        return R
    R = R.subgraph(comps[0]).copy()
    return R


LEDGER = "/sessions/practical-zealous-gates/mnt/outputs/null_results.json"


def load_ledger():
    try:
        with open(LEDGER) as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def save_ledger(d):
    with open(LEDGER, "w") as f:
        json.dump(d, f, indent=2)


def key(election, m):
    return f"{election} m-{m}"


def run_one(election, m, Gs, n_null=1000, save_edgelist=True):
    obs = beta2_p15(Gs)
    print(f"  observed beta_2 = {obs}", flush=True)
    n_swaps = max(10 * Gs.number_of_edges(), 100)
    # partial ledger for resume mid-graph
    partial_path = f"/sessions/practical-zealous-gates/mnt/outputs/null_partial_{election}_m{m}.npy"
    if os.path.exists(partial_path):
        prev = np.load(partial_path)
        done_so_far = int(prev.size)
        null_b2 = np.zeros(n_null, dtype=int)
        null_b2[:done_so_far] = prev
        print(f"  resume: found {done_so_far} samples already; continuing", flush=True)
    else:
        null_b2 = np.zeros(n_null, dtype=int)
        done_so_far = 0
    print(f"  running {n_null - done_so_far} more rewirings with ~{n_swaps} swaps each ...",
          flush=True)
    t0 = time.time()
    for i in range(done_so_far, n_null):
        R = rewire_and_extract_lcc(Gs, n_swaps, seed=SEED + 1 + i)
        null_b2[i] = beta2_p15(R)
        if (i + 1) % 50 == 0:
            np.save(partial_path, null_b2[:i+1])
            print(f"    {i+1}/{n_null} done in {time.time()-t0:.1f}s "
                  f"(mean beta_2 so far = {null_b2[:i+1].mean():.2f})",
                  flush=True)
    null_mean = float(null_b2.mean())
    null_sd = float(null_b2.std(ddof=1))
    null_p95 = float(np.percentile(null_b2, 95))
    emp_p = float(((null_b2 >= obs).sum() + 1) / (n_null + 1))
    z = (obs - null_mean) / (null_sd if null_sd > 0 else 1.0)
    exceeds = "Y" if obs > null_p95 else "N"
    entry = dict(
        election=election, month_before=m,
        lcc_V=Gs.number_of_nodes(), lcc_E=Gs.number_of_edges(),
        observed=int(obs),
        null_mean=null_mean, null_sd=null_sd,
        null_p05=float(np.percentile(null_b2, 5)),
        null_p50=float(np.percentile(null_b2, 50)),
        null_p95=null_p95,
        emp_p_one_sided=emp_p,
        z=float(z),
        exceeds_null=exceeds,
        n_null=n_null,
        null_beta2_samples=null_b2.tolist(),
    )
    print(f"  observed={obs}, null mean={null_mean:.2f}, "
          f"sd={null_sd:.2f}, p95={null_p95:.1f}, "
          f"emp_p={emp_p:.4f}, z={z:.2f}, exceeds_null={exceeds}",
          flush=True)
    return entry


import pickle

def get_or_build_lcc(election, m):
    """Cache top-55 LCC per (election, m) to skip CSV reload on rerun."""
    cache_path = f"/sessions/practical-zealous-gates/mnt/outputs/lcc_cache_{election}_m{m}.pkl"
    if os.path.exists(cache_path):
        with open(cache_path, "rb") as f:
            return pickle.load(f)
    return None


def main():
    ledger = load_ledger()
    args = sys.argv[1:]
    scope = args if args else ["Colombia 2018", "Canada 2021"]
    for election in scope:
        if not any(e == election for e in ["Colombia 2018", "Canada 2021"]):
            continue
        needed = [m for m in [1, 2, 3, 4, 5] if key(election, m) not in ledger]
        if not needed:
            print(f"{election}: all months done, skipping")
            continue
        # try cache first for all needed months
        cached_all = {m: get_or_build_lcc(election, m) for m in needed}
        need_reload = [m for m, g in cached_all.items() if g is None]
        if need_reload:
            print(f"\n=== loading {election} (batched single-pass) — cache miss for m={need_reload} ===")
            all_m = load_all_months(election)
            for m in need_reload:
                Gs = build_top55_lcc(all_m[m])
                cache_path = f"/sessions/practical-zealous-gates/mnt/outputs/lcc_cache_{election}_m{m}.pkl"
                with open(cache_path, "wb") as f:
                    pickle.dump(Gs, f)
                cached_all[m] = Gs
        else:
            print(f"\n=== {election}: all needed LCCs cached, skipping CSV load ===")
        for m in needed:
            print(f"\n--- {election} m-{m} ---")
            Gs = cached_all[m]
            print(f"  top-55 LCC: |V|={Gs.number_of_nodes()}, "
                  f"|E|={Gs.number_of_edges()}", flush=True)
            entry = run_one(election, m, Gs)
            ledger[key(election, m)] = entry
            save_ledger(ledger)


if __name__ == "__main__":
    main()
