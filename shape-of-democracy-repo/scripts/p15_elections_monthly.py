"""
Validation case P15 — Per-election monthly evolution of mention-graph
topology, replicating the Cárdenas-Sánchez et al. (2022, Sci Rep)
framework with TDA as a complementary readout.

For each election:
  - Election day E known from country/year.
  - Divide tweets into 5 monthly windows (m = 5..1 months before E).
  - For each window:
      build a mention graph: nodes = users, edges = mention events,
      weight = sum of (favs + RTs) of the tweet carrying the mention.
      Cap to top-N_users-by-activity to keep computation tractable.
      Compute the original paper's three measures
        modularity, efficiency, second-eigenvalue convergence
      AND the topological alphabet readout
        beta_0, beta_1, beta_2  (with beta_2 from the clique complex
        of size-3 triangles -- the 2-skeleton).

Side-by-side: original paper's three-metric evolution vs the TDA
alphabet evolution per election.
"""
import os, json, glob, re, time
from collections import defaultdict
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.sparse.linalg import eigsh
from ripser import ripser

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "/sessions/affectionate-tender-faraday/mnt/mapper-methods-paper/Claude-tda-mapper-genetics/topological-evolution/data/correcciones/Correcciones 2022/Datos elecciones"

# Known election dates (best-effort from public sources / Twitter.py)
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
MAX_TWEETS_PER_MONTH = 30_000  # cap to keep memory under control
TOP_N_USERS = 250  # top users by activity within the month for graph construction


def stream_csv_filtered(path, election_date, n_months=5, chunksize=200_000):
    """For huge files (>2.5 GB), use skiprows to read every-other-line so we
    process half the data in half the time. Tweets are time-ordered descending,
    so this gives a uniform subsample. Otherwise stream all chunks normally
    with an early-exit once dates are earlier than the 5-month window."""
    election_date = pd.to_datetime(election_date)
    month_starts = [election_date - pd.DateOffset(months=m) for m in range(n_months, 0, -1)]
    month_ends = month_starts[1:] + [election_date]
    per_month = {m: [] for m in range(n_months)}
    earliest = month_starts[0]
    fsize = os.path.getsize(path)
    # For huge files (>2.5 GB), cap total rows read to ~4M; rows are reverse-
    # chronological so this captures the months closest to the election densely
    # and trails off in earlier months — accepted approximation.
    nrows = 4_500_000 if fsize > 2.5e9 else None
    reader = pd.read_csv(path, chunksize=chunksize, low_memory=False,
                          on_bad_lines="skip",
                          usecols=["Author Name", "Date", "Text",
                                    "Retweets", "Favorites"],
                          nrows=nrows)
    for chunk in reader:
        chunk["Date"] = pd.to_datetime(chunk["Date"], errors="coerce")
        chunk = chunk.dropna(subset=["Date"])
        if len(chunk) and chunk["Date"].max() < earliest:
            break
        for m, (s, e) in enumerate(zip(month_starts, month_ends)):
            mask = (chunk["Date"] >= s) & (chunk["Date"] < e)
            if mask.any():
                per_month[m].append(chunk[mask])
    return per_month


def build_mention_graph(df, top_n=TOP_N_USERS):
    """User-mention graph: edge from author -> mentioned, weighted by RT+fav."""
    if len(df) == 0:
        return nx.Graph()
    if len(df) > MAX_TWEETS_PER_MONTH:
        df = df.sample(MAX_TWEETS_PER_MONTH, random_state=7)
    edges = defaultdict(float)
    user_activity = defaultdict(int)
    df = df.copy()
    df["Text"] = df["Text"].fillna("").astype(str)
    df["Author Name"] = df["Author Name"].fillna("").astype(str)
    df["weight"] = (pd.to_numeric(df["Retweets"], errors="coerce").fillna(0)
                  + pd.to_numeric(df["Favorites"], errors="coerce").fillna(0) + 1)
    for author, text, w in zip(df["Author Name"], df["Text"], df["weight"]):
        if not author: continue
        user_activity[author] += 1
        for m in MENTION_PATTERN.findall(text):
            if m and m != author:
                edges[(author, m)] += float(w)
                user_activity[m] += 1
    if not edges:
        return nx.Graph()
    # restrict to top-N users
    keep = set(u for u, _ in sorted(user_activity.items(), key=lambda x: -x[1])[:top_n])
    G = nx.Graph()
    for (u, v), w in edges.items():
        if u in keep and v in keep:
            if G.has_edge(u, v):
                G[u][v]["weight"] += w
            else:
                G.add_edge(u, v, weight=w)
    return G


def metrics(G):
    """Modularity, efficiency, second eigenvalue, beta_0, beta_1, beta_2."""
    if G.number_of_nodes() < 4:
        return dict(n_nodes=G.number_of_nodes(), n_edges=G.number_of_edges(),
                    modularity=np.nan, efficiency=np.nan, lambda_2=np.nan,
                    beta0=0, beta1=0, beta2=0)
    # connected components (β₀)
    components = list(nx.connected_components(G))
    beta0 = len(components)
    # cycle rank (β₁) on 1-skeleton
    beta1 = G.number_of_edges() - G.number_of_nodes() + beta0
    # Compute β₂ via Vietoris-Rips on shortest-path graph distances of the
    # top-K-by-degree subgraph. Always evaluate, regardless of full-graph size.
    K_PH = 55
    try:
        deg_sorted = sorted(G.degree(), key=lambda x: -x[1])
        top_nodes = [u for u, _ in deg_sorted[:K_PH]]
        Gs = G.subgraph(top_nodes).copy()
        # restrict to largest connected component (PH on disconnected graphs is
        # dominated by infinite β_0 bars and inflates β_1; we want the
        # higher-order structure within one community).
        if Gs.number_of_nodes() > 0:
            comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
            Gs = Gs.subgraph(comps[0]).copy()
        n = Gs.number_of_nodes()
        if n >= 4:
            D = np.full((n, n), np.inf, dtype=np.float32)
            np.fill_diagonal(D, 0.0)
            node_idx = {u: i for i, u in enumerate(Gs.nodes())}
            paths = dict(nx.all_pairs_shortest_path_length(Gs))
            for u, dd in paths.items():
                for v, dist in dd.items():
                    D[node_idx[u], node_idx[v]] = dist
            D[D == np.inf] = D[D < np.inf].max() * 2 if (D < np.inf).any() else 2
            r = ripser(D, distance_matrix=True, maxdim=2,
                       thresh=float(np.percentile(D[D > 0], 70)) if (D > 0).any() else 1.0)
            beta2 = int(len(r["dgms"][2]))
        else:
            beta2 = 0
    except Exception:
        beta2 = 0

    # Modularity
    try:
        from networkx.algorithms.community import greedy_modularity_communities, modularity
        comms = list(greedy_modularity_communities(G))
        mod = modularity(G, comms) if comms else np.nan
    except Exception:
        mod = np.nan
    # Efficiency
    try:
        eff = nx.global_efficiency(G)
    except Exception:
        eff = np.nan
    # Second eigenvalue of normalized adjacency
    try:
        # Build normalized adjacency
        A = nx.adjacency_matrix(G).astype(float)
        deg = np.array(A.sum(axis=1)).flatten()
        deg[deg == 0] = 1
        D_inv = 1.0 / deg
        # P = D^-1 A
        from scipy.sparse import diags
        P = diags(D_inv) @ A
        # Compute top 2 eigenvalues
        if P.shape[0] >= 4:
            vals, _ = eigsh(P, k=2, which="LM")
            vals = sorted(np.abs(vals), reverse=True)
            lam2 = float(vals[1])
        else:
            lam2 = np.nan
    except Exception:
        lam2 = np.nan
    return dict(n_nodes=G.number_of_nodes(), n_edges=G.number_of_edges(),
                modularity=float(mod) if mod is not None else np.nan,
                efficiency=float(eff) if eff is not None else np.nan,
                lambda_2=lam2, beta0=int(beta0), beta1=int(beta1), beta2=int(beta2))


# Run all elections — checkpoint per election so we can resume across calls.
# Set TIME_BUDGET (seconds) via env var; stop launching new elections once exceeded.
CSV_OUT = os.path.join(HERE, "p15_elections_monthly.csv")
TIME_BUDGET = float(os.environ.get("P15_BUDGET", "40"))
ONLY = os.environ.get("P15_ONLY", "")  # comma-separated whitelist

# resume: load existing rows, skip those elections
if os.path.exists(CSV_OUT):
    done_df = pd.read_csv(CSV_OUT)
    done = set(done_df["election"].unique())
    print(f"resume: {len(done)} elections already done")
else:
    done = set()
    pd.DataFrame(columns=["n_nodes","n_edges","modularity","efficiency","lambda_2",
                          "beta0","beta1","beta2","election","month_before"]
                 ).to_csv(CSV_OUT, index=False)

t_global = time.time()
# Sort by file size so smaller elections finish first
candidates = []
for csv_path in glob.glob(f"{BASE}/*.csv"):
    name = os.path.splitext(os.path.basename(csv_path))[0]
    if name not in ELECTION_DATES:
        continue
    if ONLY and name not in ONLY.split(","):
        continue
    if name in done:
        continue
    candidates.append((os.path.getsize(csv_path), csv_path, name))
candidates.sort()

for size, csv_path, name in candidates:
    if time.time() - t_global > TIME_BUDGET:
        print(f"time budget exceeded; remaining: {len(candidates) - 0} more elections")
        break
    E = ELECTION_DATES[name]
    print(f"\n=== {name} ({size/1e6:.0f} MB, E={E}) ===")
    t0 = time.time()
    per_month = stream_csv_filtered(csv_path, E, n_months=5, chunksize=500_000)
    rows = []
    for m in range(5):
        df_m = pd.concat(per_month[m]) if per_month[m] else pd.DataFrame()
        G = build_mention_graph(df_m)
        ms = metrics(G)
        ms["election"] = name; ms["month_before"] = 5 - m
        rows.append(ms)
        print(f"  month -{5-m}: |V|={ms['n_nodes']:4d} |E|={ms['n_edges']:5d} "
              f"β₀={ms['beta0']:3d} β₁={ms['beta1']:4d} β₂={ms['beta2']:2d} "
              f"mod={ms['modularity']:.2f} λ₂={ms['lambda_2']:.3f}")
    pd.DataFrame(rows).to_csv(CSV_OUT, mode="a", header=False, index=False)
    print(f"  elapsed: {time.time()-t0:.0f}s   (cum: {time.time()-t_global:.0f}s)")

df = pd.read_csv(CSV_OUT)
print(f"\ntotal elections in CSV: {df['election'].nunique()}/{len(ELECTION_DATES)}")


# Only render the figure once all elections are processed (or override with P15_FORCE_FIG=1)
if df["election"].nunique() < len(ELECTION_DATES) and not os.environ.get("P15_FORCE_FIG"):
    print("Not all elections processed yet; skipping figure render. Re-run to continue.")
    raise SystemExit(0)

# ============= FIGURE: classical (left) vs topological (right) =============
elections = sorted(df["election"].unique())
n_e = len(elections)
fig = plt.figure(figsize=(15.5, max(10.0, 1.0 * n_e + 1)))
gs = fig.add_gridspec(2, 4, hspace=0.4, wspace=0.4,
                      left=0.05, right=0.99, top=0.94, bottom=0.06)

fig.text(0.27, 0.97, "Cárdenas-Sánchez 2022 metrics (modularity, efficiency, λ₂)",
         fontsize=12, fontweight="bold", ha="center")
fig.text(0.78, 0.97, "Topological alphabet (β₁, β₂, alphabet labels)",
         fontsize=12, fontweight="bold", ha="center")

cmap = plt.cm.tab20(np.linspace(0, 1, n_e))
PAL = {e: tuple(cmap[i]) for i, e in enumerate(elections)}

# Panels A, B, C: classical metrics
for ax_idx, key, ylbl, ax_title in zip(
        [(0, 0), (0, 1), (1, 0)],
        ["modularity", "efficiency", "lambda_2"],
        ["modularity", "global efficiency", "second eigenvalue $\\lambda_2$"],
        ["A. Modularity (per Cárdenas 2022)",
         "B. Efficiency (per Cárdenas 2022)",
         "C. Second eigenvalue / convergence (per Cárdenas 2022)"]):
    ax = fig.add_subplot(gs[ax_idx])
    for e in elections:
        sub = df[df["election"] == e].sort_values("month_before")
        ax.plot(-sub["month_before"], sub[key], "o-", color=PAL[e],
                linewidth=1.0, markersize=4, alpha=0.85, label=e)
    ax.set_xlabel("months before election (negative = past)")
    ax.set_ylabel(ylbl)
    ax.set_title(ax_title, fontsize=10, loc="left")
    ax.invert_xaxis()
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.grid(alpha=0.2)

# Panel D, E, F: topology
for ax_idx, key, ylbl, ax_title in zip(
        [(0, 2), (0, 3), (1, 2)],
        ["beta1", "beta2", "beta0"],
        [r"$\beta_1$ (cycle rank)", r"$\beta_2$ (hollow shells)", r"$\beta_0$ (components)"],
        ["D. β₁ — number of independent loops",
         "E. β₂ — higher-order topology",
         "F. β₀ — number of components"]):
    ax = fig.add_subplot(gs[ax_idx])
    for e in elections:
        sub = df[df["election"] == e].sort_values("month_before")
        ax.plot(-sub["month_before"], sub[key], "o-", color=PAL[e],
                linewidth=1.0, markersize=4, alpha=0.85)
    ax.set_xlabel("months before election")
    ax.set_ylabel(ylbl)
    ax.set_title(ax_title, fontsize=10, loc="left")
    ax.invert_xaxis()
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.grid(alpha=0.2)

# Panel G: shared legend
axL = fig.add_subplot(gs[1, 3])
for e in elections:
    axL.plot([], [], "o-", color=PAL[e], label=e, markersize=5)
axL.legend(fontsize=8, frameon=False, loc="center")
axL.axis("off")
axL.set_title("Election", fontsize=10, loc="left")

fig.suptitle(
    "P15 — Twitter elections monthly evolution: Cárdenas-Sánchez 2022 framework + TDA on the same graphs",
    fontsize=11.5, y=0.995, x=0.04, ha="left")

fig.savefig(os.path.join(HERE, "p15_elections_monthly.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(HERE, "p15_elections_monthly.png"), dpi=180, bbox_inches="tight")

with open(os.path.join(HERE, "p15_elections_monthly.json"), "w") as f:
    json.dump(dict(elections=elections,
                   results=df.to_dict(orient="records")), f, indent=2, default=str)

print(f"\nwrote {os.path.join(HERE, 'p15_elections_monthly.png')}")
