"""
P15 — network 1-skeletons and 2-skeletons for the Twitter elections corpus.

For each election we rebuild the mention graph for the month immediately
before the election (month -1, the densest, most diagnostic window), compute
persistent homology on the top-55-by-degree subgraph (the same subgraph used
by p15_elections_monthly.py for β₂), and render four views:

  (1) 1-skeleton of the full top-250-by-activity mention graph (nodes + edges)
  (2) 2-skeleton on the top-55 PH subgraph: triangles filled in (orange),
      tetrahedra outlined in red (where a K_4 clique exists in the graph)
  (3) Persistence diagram H_0 / H_1 / H_2 from Vietoris-Rips on graph distances
  (4) the alphabet trajectory across the 5 months (β_1, β_2 vs month)

Outputs:
  p15_networks_featured.pdf/png    — 4 most distinctive elections, full detail
  p15_networks_all16.pdf/png       — all 16 elections, 1-skeleton small-multiples
"""
import os, glob, time, re
from collections import defaultdict
from itertools import combinations
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPoly
from scipy.sparse.linalg import eigsh
from ripser import ripser

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "/sessions/affectionate-tender-faraday/mnt/mapper-methods-paper/Claude-tda-mapper-genetics/topological-evolution/data/correcciones/Correcciones 2022/Datos elecciones"

ELECTION_DATES = {
    "Albania 2021":     "2021-04-25", "Argentina 2019":   "2019-10-27",
    "Armenia 2021":     "2021-06-20", "Belarus 2020":     "2020-08-09",
    "Benin 2021":       "2021-04-11", "Canada 2021":      "2021-09-20",
    "Colombia 2018":    "2018-05-27", "Colombia 2018 a":  "2018-05-27",
    "Colombia 2018 nc": "2018-05-27", "Egypt 2018":       "2018-03-26",
    "Germany 2021":     "2021-09-26", "Malaysia 2018":    "2018-05-09",
    "Mexico 2018":      "2018-07-01", "South Korea 2017": "2017-05-09",
    "Spain 2019":       "2019-04-28", "Thailand 2019":    "2019-03-24",
}

MENTION_PATTERN = re.compile(r"@(\w+)")
MAX_TWEETS_PER_MONTH = 30_000
TOP_N_USERS = 250

# featured elections: most interpretively distinctive
FEATURED = ["Colombia 2018", "Canada 2021", "Belarus 2020", "Mexico 2018"]


def load_month_minus1_graph(name, csv_path):
    """Stream the CSV and build the mention graph for the month immediately
    before election day (month -1), restricted to the top-250 most active users.

    Caches a node/edge list to /tmp so the script is fast on re-runs."""
    cache = f"/tmp/p15_graph_{re.sub(chr(32),'_',name)}.npz"
    if os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        G = nx.Graph()
        G.add_nodes_from([str(u) for u in d["nodes"]])
        for u, v, w in d["edges"]:
            G.add_edge(str(u), str(v), weight=float(w))
        return G

    election_date = pd.to_datetime(ELECTION_DATES[name])
    s, e = election_date - pd.DateOffset(months=1), election_date

    fsize = os.path.getsize(csv_path)
    nrows = 4_500_000 if fsize > 2.5e9 else None
    parts = []
    for chunk in pd.read_csv(csv_path, chunksize=500_000, low_memory=False,
                              on_bad_lines="skip", nrows=nrows,
                              usecols=["Author Name","Date","Text","Retweets","Favorites"]):
        chunk["Date"] = pd.to_datetime(chunk["Date"], errors="coerce")
        chunk = chunk.dropna(subset=["Date"])
        # No early-exit: some files are forward-chronological (Argentina) and
        # would cause us to miss month -1 if we bail on early dates.
        m = (chunk["Date"] >= s) & (chunk["Date"] < e)
        if m.any():
            parts.append(chunk[m])
    df = pd.concat(parts) if parts else pd.DataFrame()
    if len(df) > MAX_TWEETS_PER_MONTH:
        df = df.sample(MAX_TWEETS_PER_MONTH, random_state=7)

    if len(df) == 0:
        return nx.Graph()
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
        for m in MENTION_PATTERN.findall(text):
            if m and m != author:
                edges[(author, m)] += float(w)
                user_activity[m] += 1
    if not edges:
        return nx.Graph()
    keep = set(u for u, _ in sorted(user_activity.items(), key=lambda x: -x[1])[:TOP_N_USERS])
    G = nx.Graph()
    for (u, v), w in edges.items():
        if u in keep and v in keep:
            if G.has_edge(u, v):
                G[u][v]["weight"] += w
            else:
                G.add_edge(u, v, weight=w)
    # cache
    nodes = list(G.nodes())
    elist = [(u, v, G[u][v]["weight"]) for u, v in G.edges()]
    np.savez(cache, nodes=np.array(nodes, dtype=object),
             edges=np.array(elist, dtype=object))
    return G


def graph_distance_matrix(G):
    nodes = list(G.nodes())
    n = len(nodes)
    D = np.full((n, n), np.inf, dtype=np.float32)
    np.fill_diagonal(D, 0.0)
    idx = {u: i for i, u in enumerate(nodes)}
    for u, dd in dict(nx.all_pairs_shortest_path_length(G)).items():
        for v, dist in dd.items():
            D[idx[u], idx[v]] = dist
    if (D == np.inf).any():
        m = D[D < np.inf].max() if (D < np.inf).any() else 1.0
        D[D == np.inf] = 2 * m
    return D, nodes


def topology_subgraph(G, K=55):
    """Top-K-by-degree, restricted to largest CC — same as p15_elections_monthly."""
    if G.number_of_nodes() == 0:
        return G
    top_nodes = [u for u, _ in sorted(G.degree(), key=lambda x: -x[1])[:K]]
    Gs = G.subgraph(top_nodes).copy()
    if Gs.number_of_nodes() > 0:
        comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
        Gs = Gs.subgraph(comps[0]).copy()
    return Gs


def sparse_backbone(G, K=25, edge_quantile=0.55):
    """Top-K-by-degree subgraph, keeping only edges above the edge_quantile of
    weights. Used for the readable 2-skeleton view, NOT for PH (PH stays on
    the full top-55 LCC for consistency with p15_elections_monthly)."""
    if G.number_of_nodes() == 0:
        return G
    top_nodes = [u for u, _ in sorted(G.degree(), key=lambda x: -x[1])[:K]]
    Gs = G.subgraph(top_nodes).copy()
    if Gs.number_of_edges() == 0:
        return Gs
    weights = np.array([d.get("weight", 1.0) for _, _, d in Gs.edges(data=True)])
    thr = np.quantile(weights, edge_quantile) if len(weights) else 0
    to_drop = [(u, v) for u, v, d in Gs.edges(data=True) if d.get("weight", 1.0) < thr]
    Gs.remove_edges_from(to_drop)
    # restrict to LCC after thresholding
    if Gs.number_of_nodes() > 0:
        comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
        if comps:
            Gs = Gs.subgraph(comps[0]).copy()
    return Gs


def find_triangles(G):
    """Enumerate triangles (3-cliques)."""
    tris = []
    nodes = list(G.nodes())
    nbrs = {u: set(G.neighbors(u)) for u in nodes}
    seen = set()
    for u in nodes:
        for v in nbrs[u]:
            if v <= u: continue
            for w in nbrs[u] & nbrs[v]:
                if w <= v: continue
                tris.append((u, v, w))
    return tris


def find_tetrahedra(G):
    """4-cliques."""
    tets = []
    nodes = list(G.nodes())
    nbrs = {u: set(G.neighbors(u)) for u in nodes}
    for u, v, w in find_triangles(G):
        for x in nbrs[u] & nbrs[v] & nbrs[w]:
            if x > w:
                tets.append((u, v, w, x))
    return tets


def make_panel_for_election(name, G, ax_skel, ax_zoom, ax_pd, ax_alpha,
                             trajectory_df, color):
    """Render the four-panel view for one election."""
    # ------ 1-skeleton, full top-250 mention graph ------
    if G.number_of_nodes() > 0:
        try:
            pos = nx.spring_layout(G, seed=7, k=0.5/np.sqrt(G.number_of_nodes()),
                                    iterations=40)
        except Exception:
            pos = nx.random_layout(G, seed=7)
        # color nodes by degree
        deg = dict(G.degree())
        node_color = [deg[u] for u in G.nodes()]
        node_size = [10 + 2.5*np.sqrt(deg[u]) for u in G.nodes()]
        nx.draw_networkx_edges(G, pos, ax=ax_skel, alpha=0.10,
                                edge_color="#666", width=0.4)
        nx.draw_networkx_nodes(G, pos, ax=ax_skel, node_size=node_size,
                                node_color=node_color, cmap="viridis",
                                edgecolors="white", linewidths=0.3, alpha=0.9)
    ax_skel.set_title(f"{name}\n1-skeleton, month $-$1   "
                      f"|V|={G.number_of_nodes()}, |E|={G.number_of_edges()}",
                      fontsize=9, loc="left")
    ax_skel.axis("off")

    # ------ 2-skeleton zoom: sparsified top-25 backbone (readable) ------
    Gb = sparse_backbone(G, K=25, edge_quantile=0.55)
    if Gb.number_of_nodes() > 3:
        try:
            pos2 = nx.kamada_kawai_layout(Gb)
        except Exception:
            pos2 = nx.spring_layout(Gb, seed=7)
        # triangles (filled, modest alpha so overlaps still readable)
        tris = find_triangles(Gb)
        for u, v, w in tris:
            tri = MplPoly(np.array([pos2[u], pos2[v], pos2[w]]),
                           closed=True, facecolor="#ff7f0e", alpha=0.18,
                           edgecolor="#cc6600", linewidth=0.3, zorder=1)
            ax_zoom.add_patch(tri)
        # tetrahedra (4-cliques) — outline all 4 faces in red
        tets = find_tetrahedra(Gb)
        for u, v, w, x in tets:
            for a, b, c in [(u,v,w),(u,v,x),(u,w,x),(v,w,x)]:
                tri = MplPoly(np.array([pos2[a], pos2[b], pos2[c]]),
                               closed=True, facecolor="none",
                               edgecolor="#c53030", alpha=0.75,
                               linewidth=1.2, zorder=2)
                ax_zoom.add_patch(tri)
        nx.draw_networkx_edges(Gb, pos2, ax=ax_zoom, alpha=0.65,
                                edge_color="#222", width=0.9)
        degb = dict(Gb.degree())
        nx.draw_networkx_nodes(Gb, pos2, ax=ax_zoom,
                                node_size=[40 + 5*np.sqrt(d) for d in degb.values()],
                                node_color=list(degb.values()),
                                cmap="viridis",
                                edgecolors="white", linewidths=0.5, alpha=0.95)
        xs = [p[0] for p in pos2.values()]; ys = [p[1] for p in pos2.values()]
        if xs:
            mx = 0.06*(max(xs)-min(xs)+1e-3); my = 0.06*(max(ys)-min(ys)+1e-3)
            ax_zoom.set_xlim(min(xs)-mx, max(xs)+mx)
            ax_zoom.set_ylim(min(ys)-my, max(ys)+my)
        ax_zoom.set_title(f"2-skeleton (top-25 backbone)\n"
                          f"{len(tris)} triangles, {len(tets)} tetrahedra (red outline)",
                          fontsize=9, loc="left")
    else:
        ax_zoom.set_title("2-skeleton (insufficient data)", fontsize=9, loc="left")
    ax_zoom.axis("off")

    # ------ persistence BARCODE on FULL top-55 LCC (the actual β₁/β₂ source) ------
    # Barcodes are much more readable than PDs for graph-distance PH because
    # birth/death times are integer (or near-integer) on dense graphs, so PDs
    # collapse to a few overlapping points whereas barcodes show every interval
    # as a distinct horizontal bar.
    Gs = topology_subgraph(G, K=55)
    if Gs.number_of_nodes() >= 4:
        D, _ = graph_distance_matrix(Gs)
        try:
            r = ripser(D, distance_matrix=True, maxdim=2,
                        thresh=float(np.percentile(D[D > 0], 70)) if (D > 0).any() else 1.0)
            h0, h1, h2 = r["dgms"]
            # cap any infinite deaths at the threshold for plotting
            mx = max(1.0, np.nanmax([
                h0[np.isfinite(h0)].max() if h0[np.isfinite(h0)].size else 1.0,
                h1[np.isfinite(h1)].max() if h1[np.isfinite(h1)].size else 1.0,
                h2[np.isfinite(h2)].max() if h2[np.isfinite(h2)].size else 1.0,
            ]))
            cap = 1.05 * mx
            # Sort and stack bars per dimension; keep H_0 collapsed as a small
            # density strip at the top so H_1 / H_2 — the alphabet's signal —
            # get the visual real estate.
            def _interp(h):
                """Replace inf with cap, sort by birth then death."""
                if not len(h): return np.zeros((0, 2))
                hh = h.copy().astype(float)
                hh[~np.isfinite(hh)] = cap
                idx = np.lexsort((hh[:, 1], hh[:, 0]))
                return hh[idx]
            bars_h2 = _interp(h2)
            bars_h1 = _interp(h1)
            bars_h0 = _interp(h0)

            y = 0
            # H_2: orange, on top
            for b, d in bars_h2:
                ax_pd.plot([b, d], [y, y], color="#ff7f0e", linewidth=2.4,
                            solid_capstyle="butt")
                y += 1
            n2 = y
            # gap
            y += 1
            # H_1: red
            for b, d in bars_h1:
                ax_pd.plot([b, d], [y, y], color="#c53030", linewidth=1.6,
                            solid_capstyle="butt")
                y += 1
            n1 = y - n2 - 1
            # gap
            y += 1
            # H_0: blue, thin (skip the longest infinite bar that anchors at 0)
            n_h0_show = min(20, len(bars_h0))  # cap to keep figure readable
            for b, d in bars_h0[:n_h0_show]:
                ax_pd.plot([b, d], [y, y], color="#2b6cb0", linewidth=1.2,
                            solid_capstyle="butt", alpha=0.7)
                y += 1
            n0 = n_h0_show

            # annotations
            ax_pd.set_xlabel("filtration scale (graph distance)", fontsize=8)
            ax_pd.set_ylim(-1, max(y, 6) + 0.5)
            ax_pd.set_xlim(-0.05*cap, cap*1.05)
            ax_pd.set_yticks([])
            ax_pd.text(cap*1.02, n2/2, f"$H_2$\n(n={len(bars_h2)})",
                       color="#ff7f0e", fontsize=7.5, va="center", ha="left")
            ax_pd.text(cap*1.02, n2 + 1 + n1/2, f"$H_1$\n(n={len(bars_h1)})",
                       color="#c53030", fontsize=7.5, va="center", ha="left")
            ax_pd.text(cap*1.02, n2 + n1 + 2 + n0/2,
                       f"$H_0$\n(n={len(bars_h0)})",
                       color="#2b6cb0", fontsize=7.5, va="center", ha="left")
            ax_pd.set_title("Persistence barcode\n"
                            f"$\\beta_1$ = {len(bars_h1)},  $\\beta_2$ = {len(bars_h2)}",
                            fontsize=9, loc="left")
            for s in ["top", "right", "left"]: ax_pd.spines[s].set_visible(False)
            ax_pd.grid(axis="x", alpha=0.2)
        except Exception as e:
            ax_pd.text(0.5, 0.5, f"barcode failed:\n{e}", ha="center", va="center",
                       transform=ax_pd.transAxes, fontsize=7)
            ax_pd.axis("off")
    else:
        ax_pd.axis("off")

    # ------ alphabet trajectory ------
    sub = trajectory_df[trajectory_df["election"] == name].sort_values("month_before")
    if len(sub):
        x = -sub["month_before"].values
        ax_alpha.plot(x, sub["beta1"], "o-", color="#c53030", label=r"$\beta_1$",
                       linewidth=1.6, markersize=4)
        ax2 = ax_alpha.twinx()
        ax2.plot(x, sub["beta2"], "s--", color="#ff7f0e", label=r"$\beta_2$",
                 linewidth=1.4, markersize=4)
        ax_alpha.set_xlabel("months before election", fontsize=8)
        ax_alpha.set_ylabel(r"$\beta_1$", color="#c53030", fontsize=8)
        ax2.set_ylabel(r"$\beta_2$", color="#ff7f0e", fontsize=8)
        ax_alpha.tick_params(axis="y", colors="#c53030", labelsize=7)
        ax2.tick_params(axis="y", colors="#ff7f0e", labelsize=7)
        ax_alpha.tick_params(axis="x", labelsize=7)
        ax_alpha.invert_xaxis()
        ax_alpha.set_title("Alphabet trajectory", fontsize=9, loc="left")
        for s in ["top"]:
            ax_alpha.spines[s].set_visible(False); ax2.spines[s].set_visible(False)
        ax_alpha.grid(alpha=0.2)
    else:
        ax_alpha.axis("off")


def main():
    traj = pd.read_csv(os.path.join(HERE, "p15_elections_monthly.csv"))

    # ============================================================
    # FEATURED PANEL: 4 most distinctive elections, 4 columns each
    # ============================================================
    fig, axes = plt.subplots(len(FEATURED), 4, figsize=(16, 3.5 * len(FEATURED)))
    if len(FEATURED) == 1:
        axes = np.array([axes])
    for i, name in enumerate(FEATURED):
        path = f"{BASE}/{name}.csv"
        print(f"=== featured: {name} ===")
        t0 = time.time()
        G = load_month_minus1_graph(name, path)
        print(f"  graph |V|={G.number_of_nodes()} |E|={G.number_of_edges()}  "
              f"({time.time()-t0:.0f}s)")
        make_panel_for_election(name, G, axes[i, 0], axes[i, 1], axes[i, 2],
                                  axes[i, 3], traj, color="#2b6cb0")
    fig.suptitle("P15 — networks, 2-skeletons, persistence, and alphabet trajectory "
                  "for four interpretively distinctive elections",
                  fontsize=12, y=0.998, x=0.04, ha="left")
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out = os.path.join(HERE, "p15_networks_featured")
    fig.savefig(out + ".pdf", bbox_inches="tight")
    fig.savefig(out + ".png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}.png")

    # ============================================================
    # ALL-16 SMALL MULTIPLES: 1-skeleton at month -1
    # ============================================================
    elections = [n for n in ELECTION_DATES if n != "Benin 2021"]  # benin sparse
    elections.append("Benin 2021")
    fig, axes = plt.subplots(4, 4, figsize=(16, 16))
    for i, name in enumerate(elections):
        ax = axes.flat[i]
        path = f"{BASE}/{name}.csv"
        try:
            G = load_month_minus1_graph(name, path)
        except Exception as e:
            print(f"  [{name}] failed: {e}")
            ax.axis("off"); continue
        if G.number_of_nodes() > 0:
            try:
                pos = nx.spring_layout(G, seed=7, k=0.6/np.sqrt(G.number_of_nodes()),
                                        iterations=30)
            except Exception:
                pos = nx.random_layout(G, seed=7)
            deg = dict(G.degree())
            nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.08,
                                    edge_color="#555", width=0.3)
            nx.draw_networkx_nodes(G, pos, ax=ax,
                                    node_size=[6 + 1.8*np.sqrt(deg[u]) for u in G.nodes()],
                                    node_color=[deg[u] for u in G.nodes()],
                                    cmap="viridis",
                                    edgecolors="white", linewidths=0.2, alpha=0.9)
        # alphabet readout from trajectory
        sub = traj[(traj["election"] == name) & (traj["month_before"] == 1)]
        if len(sub):
            b1 = int(sub["beta1"].iloc[0]); b2 = int(sub["beta2"].iloc[0])
            n_v = int(sub["n_nodes"].iloc[0]); n_e = int(sub["n_edges"].iloc[0])
            letter = "K_4" if b2 > 0 else ("K_3" if b1 > 0 else "K_1")
            ax.set_title(f"{name}   ${letter}$\n"
                          f"|V|={n_v}, |E|={n_e}, $\\beta_1$={b1}, $\\beta_2$={b2}",
                          fontsize=8.5, loc="left")
        else:
            ax.set_title(f"{name}", fontsize=8.5, loc="left")
        ax.axis("off")
    fig.suptitle("P15 — mention-graph 1-skeletons for all 16 elections, "
                  "month before election day. Node colour = degree; size $\\propto \\sqrt{\\mathrm{degree}}$.",
                  fontsize=11, y=0.998, x=0.04, ha="left")
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out = os.path.join(HERE, "p15_networks_all16")
    fig.savefig(out + ".pdf", bbox_inches="tight")
    fig.savefig(out + ".png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}.png")


if __name__ == "__main__":
    main()
