"""
P15 — narrative infographic: Colombia 2018, with Canada 2021 contrast.

The story told by the data
--------------------------
Colombia 2018 was a six-candidate first round (May 27, 2018) with no
single ideological pole dominating. The mention-graph topology of the five
months before the vote shows that signal directly:
   - modularity stays low (0.15–0.39): camps blur into each other
   - lambda_2 stays low and flat (< 1.05): no convergence to consensus
   - beta_1 grows large (1,000+ independent loops): pairwise reticulation
   - beta_2 climbs to 57 by month -1: irreducibly multi-camp interaction

Canada 2021, by contrast, is a snap election dominated by a Liberal-Conservative
duel:
   - similar graph density, similar lambda_2 trajectory
   - beta_1 large but beta_2 = 0 across ALL FIVE months
The difference is exactly the K_3 / K_4 distinction: pairwise vs higher-order.
"""
import os, re
from collections import defaultdict
from itertools import combinations
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPoly, FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from ripser import ripser

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p15_networks_skeletons import (
    load_month_minus1_graph, BASE, ELECTION_DATES,
    topology_subgraph, sparse_backbone, find_triangles, find_tetrahedra,
    graph_distance_matrix,
)

HERE = os.path.dirname(os.path.abspath(__file__))
TRAJ = pd.read_csv(os.path.join(HERE, "p15_elections_monthly.csv"))


# ---------------- Colors and theme ----------------
C_K4 = "#c53030"       # Colombia accent
C_K3 = "#2b6cb0"       # Canada accent
C_TRI = "#ff9d3d"      # triangle fill
C_TET = "#c53030"      # tetrahedra outline
C_TEXT = "#1a1a1a"
C_MUTED = "#777"
C_BG = "#fafaf7"


def render_skeleton(ax, G, title="", node_cmap="viridis", k_layout=None,
                     show_edges=True, alpha_edges=0.10):
    if G.number_of_nodes() > 0:
        try:
            pos = nx.spring_layout(G, seed=7, k=k_layout or 0.55/np.sqrt(G.number_of_nodes()),
                                    iterations=40)
        except Exception:
            pos = nx.random_layout(G, seed=7)
        deg = dict(G.degree())
        if show_edges:
            nx.draw_networkx_edges(G, pos, ax=ax, alpha=alpha_edges,
                                    edge_color="#666", width=0.4)
        nx.draw_networkx_nodes(G, pos, ax=ax,
                                node_size=[10 + 2.4*np.sqrt(deg[u]) for u in G.nodes()],
                                node_color=[deg[u] for u in G.nodes()],
                                cmap=node_cmap,
                                edgecolors="white", linewidths=0.3, alpha=0.9)
    if title:
        ax.set_title(title, fontsize=10, loc="left")
    ax.axis("off")


def render_skeleton_with_2cells(ax, G, title="", K=22, edge_q=0.55,
                                  show_tetrahedra=True):
    Gb = sparse_backbone(G, K=K, edge_quantile=edge_q)
    if Gb.number_of_nodes() <= 3:
        ax.text(0.5, 0.5, "(too sparse)", ha="center", va="center",
                transform=ax.transAxes, fontsize=10, color=C_MUTED)
        ax.axis("off"); return 0, 0
    try:
        pos = nx.kamada_kawai_layout(Gb)
    except Exception:
        pos = nx.spring_layout(Gb, seed=7)
    tris = find_triangles(Gb)
    for u, v, w in tris:
        ax.add_patch(MplPoly(np.array([pos[u], pos[v], pos[w]]),
                              closed=True, facecolor=C_TRI, alpha=0.22,
                              edgecolor="#cc6600", linewidth=0.3, zorder=1))
    tets = find_tetrahedra(Gb)
    if show_tetrahedra:
        for u, v, w, x in tets:
            for a, b, c in [(u,v,w),(u,v,x),(u,w,x),(v,w,x)]:
                ax.add_patch(MplPoly(np.array([pos[a], pos[b], pos[c]]),
                                      closed=True, facecolor="none",
                                      edgecolor=C_TET, alpha=0.7,
                                      linewidth=1.0, zorder=2))
    nx.draw_networkx_edges(Gb, pos, ax=ax, alpha=0.65,
                            edge_color="#222", width=0.9)
    deg = dict(Gb.degree())
    nx.draw_networkx_nodes(Gb, pos, ax=ax,
                            node_size=[55 + 6*np.sqrt(d) for d in deg.values()],
                            node_color=list(deg.values()), cmap="viridis",
                            edgecolors="white", linewidths=0.5, alpha=0.95)
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
    if xs:
        mx = 0.07*(max(xs)-min(xs)+1e-3); my = 0.07*(max(ys)-min(ys)+1e-3)
        ax.set_xlim(min(xs)-mx, max(xs)+mx); ax.set_ylim(min(ys)-my, max(ys)+my)
    if title:
        ax.set_title(title, fontsize=10, loc="left")
    ax.axis("off")
    return len(tris), len(tets)


def render_trajectory(ax, election, ylabel_color=C_K4):
    """Trajectory of β1 and β2 over 5 months for one election."""
    sub = TRAJ[TRAJ["election"] == election].sort_values("month_before")
    if not len(sub):
        ax.axis("off"); return
    x = -sub["month_before"].values
    ax.plot(x, sub["beta1"], "o-", color=ylabel_color, linewidth=2.0,
            markersize=6, label=r"$\beta_1$ (pairwise reticulation)")
    ax2 = ax.twinx()
    ax2.plot(x, sub["beta2"], "s--", color="#ff7f0e", linewidth=1.6,
             markersize=6, label=r"$\beta_2$ (higher-order)")
    ax.set_xlabel("months before election day", fontsize=9)
    ax.set_ylabel(r"$\beta_1$", color=ylabel_color, fontsize=10)
    ax2.set_ylabel(r"$\beta_2$", color="#ff7f0e", fontsize=10)
    ax.tick_params(axis="y", colors=ylabel_color, labelsize=8)
    ax2.tick_params(axis="y", colors="#ff7f0e", labelsize=8)
    ax.tick_params(axis="x", labelsize=8)
    ax.invert_xaxis()
    for s in ["top"]: ax.spines[s].set_visible(False); ax2.spines[s].set_visible(False)
    ax.grid(alpha=0.2)
    # legend
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, frameon=False, loc="upper left")


def render_classical(ax, election):
    """Cárdenas-Sánchez 2022 trio: modularity, efficiency, λ₂ for one election."""
    sub = TRAJ[TRAJ["election"] == election].sort_values("month_before")
    if not len(sub):
        ax.axis("off"); return
    x = -sub["month_before"].values
    ax.plot(x, sub["modularity"], "o-", color="#2b6cb0", linewidth=1.5,
            markersize=5, label="modularity")
    ax.plot(x, sub["efficiency"], "s-", color="#0a9396", linewidth=1.5,
            markersize=5, label="efficiency")
    ax2 = ax.twinx()
    ax2.plot(x, sub["lambda_2"], "^-", color="#7b2cbf", linewidth=1.5,
             markersize=5, label=r"$\lambda_2$")
    ax.set_xlabel("months before election", fontsize=9)
    ax.set_ylabel("modularity / efficiency", fontsize=9, color="#2b6cb0")
    ax2.set_ylabel(r"$\lambda_2$ (consensus proxy)", fontsize=9, color="#7b2cbf")
    ax.tick_params(axis="y", colors="#2b6cb0", labelsize=8)
    ax2.tick_params(axis="y", colors="#7b2cbf", labelsize=8)
    ax.tick_params(axis="x", labelsize=8)
    ax.invert_xaxis()
    for s in ["top"]: ax.spines[s].set_visible(False); ax2.spines[s].set_visible(False)
    ax.grid(alpha=0.2)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, frameon=False, loc="upper left")


# ---------------- Build the infographic ----------------
fig = plt.figure(figsize=(16.5, 13.5), facecolor=C_BG)

# Master grid: 6 rows × 6 cols
gs = fig.add_gridspec(
    nrows=6, ncols=6,
    height_ratios=[0.6, 1.6, 1.5, 1.5, 1.4, 0.5],
    hspace=0.55, wspace=0.45,
    left=0.04, right=0.97, top=0.96, bottom=0.04,
)

# --------- Top banner: title + framing ---------
ax_top = fig.add_subplot(gs[0, :])
ax_top.axis("off")
ax_top.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.02",
                                  facecolor="#1a365d", edgecolor="none",
                                  transform=ax_top.transAxes))
ax_top.text(0.014, 0.62,
            "Colombia 2018: a six-candidate first round, read off the topology",
            fontsize=18, fontweight="bold", color="white",
            transform=ax_top.transAxes, va="center")
ax_top.text(0.014, 0.18,
            "What modularity and consensus models miss, the alphabet sees: "
            "$\\beta_2 = 57$ in the final month — the topological fingerprint "
            "of three-or-more-way camp interaction. With Canada 2021 as the "
            "two-pole control.",
            fontsize=11, color="#e9d8a6",
            transform=ax_top.transAxes, va="center", style="italic")

# --------- Row 1: Colombia mention-graph | 2-skeleton | alphabet trajectory ---------
G_co = load_month_minus1_graph("Colombia 2018", f"{BASE}/Colombia 2018.csv")
ax_co_skel = fig.add_subplot(gs[1, 0:2])
render_skeleton(ax_co_skel, G_co,
                title=f"Colombia 2018  •  month $-1$  •  May 2018\n"
                      f"|V| = {G_co.number_of_nodes()}, "
                      f"|E| = {G_co.number_of_edges()}   "
                      f"(top-250 most active accounts)")

ax_co_2sk = fig.add_subplot(gs[1, 2:4])
n_tri_co, n_tet_co = render_skeleton_with_2cells(
    ax_co_2sk, G_co, K=22, edge_q=0.50, show_tetrahedra=True)
ax_co_2sk.set_title(
    f"2-skeleton (top-22 backbone)\n"
    f"orange triangles: {n_tri_co}  •  red tetrahedra outlines: {n_tet_co}",
    fontsize=10, loc="left")

ax_co_traj = fig.add_subplot(gs[1, 4:6])
render_trajectory(ax_co_traj, "Colombia 2018", ylabel_color=C_K4)
ax_co_traj.set_title(
    "Colombia 2018: $\\beta_1$ stays high, $\\beta_2$ climbs to 57",
    fontsize=10, loc="left")

# --------- Row 2: Colombia classical trio + Mexico+Germany overlay context ---------
ax_co_class = fig.add_subplot(gs[2, 0:3])
render_classical(ax_co_class, "Colombia 2018")
ax_co_class.set_title(
    "Cárdenas-Sánchez 2022 trio for Colombia 2018:\n"
    "modularity stays $\\sim 0.15$–$0.39$  •  $\\lambda_2$ flat near 1\n"
    "(neither suggests a multi-pole structure)",
    fontsize=10, loc="left")

# β2 sweep across all elections, Colombia highlighted
ax_b2 = fig.add_subplot(gs[2, 3:6])
all_elections = sorted(TRAJ["election"].unique())
# show β2 max per election as a bar
b2_max = TRAJ.groupby("election")["beta2"].max().sort_values(ascending=False)
order = b2_max.index.tolist()
xs = np.arange(len(order))
colors = [C_K4 if e == "Colombia 2018" else
          ("#ff7f0e" if e in ("Colombia 2018 a", "Colombia 2018 nc")
           else (C_K3 if e == "Canada 2021" else "#888"))
          for e in order]
ax_b2.bar(xs, b2_max.values, color=colors, edgecolor="white", linewidth=0.5, alpha=0.9)
ax_b2.set_xticks(xs)
ax_b2.set_xticklabels([e.replace(" 20", "\n20") for e in order],
                      rotation=0, fontsize=7)
ax_b2.set_ylabel("max $\\beta_2$ across 5 months", fontsize=9)
ax_b2.set_title(
    "Higher-order topology, all 16 elections: Colombia 2018 (red) is the\n"
    "highest in the dataset.  Canada 2021 (blue): $\\beta_2 = 0$ throughout.",
    fontsize=10, loc="left")
for s in ["top", "right"]: ax_b2.spines[s].set_visible(False)
ax_b2.grid(axis="y", alpha=0.2)

# --------- Row 3: contrast — Canada 2021 ---------
G_ca = load_month_minus1_graph("Canada 2021", f"{BASE}/Canada 2021.csv")
ax_ca_skel = fig.add_subplot(gs[3, 0:2])
render_skeleton(ax_ca_skel, G_ca,
                title=f"Canada 2021  •  month $-1$  •  Aug–Sept 2021\n"
                      f"|V| = {G_ca.number_of_nodes()}, "
                      f"|E| = {G_ca.number_of_edges()}    "
                      f"(snap election: a Liberal–Conservative duel)")

ax_ca_2sk = fig.add_subplot(gs[3, 2:4])
n_tri_ca, n_tet_ca = render_skeleton_with_2cells(
    ax_ca_2sk, G_ca, K=22, edge_q=0.50, show_tetrahedra=True)
ax_ca_2sk.set_title(
    f"2-skeleton (top-22 backbone)\n"
    f"orange triangles: {n_tri_ca}  •  red tetrahedra outlines: {n_tet_ca} "
    f"— two clique-cores, thin bridge",
    fontsize=10, loc="left")

ax_ca_traj = fig.add_subplot(gs[3, 4:6])
render_trajectory(ax_ca_traj, "Canada 2021", ylabel_color=C_K3)
ax_ca_traj.set_title(
    "Canada 2021: $\\beta_2 = 0$ across ALL five months — K$_3$, not K$_4$",
    fontsize=10, loc="left")

# --------- Row 4: callouts ---------
# Colombia callout
ax_call_co = fig.add_subplot(gs[4, 0:3])
ax_call_co.axis("off")
ax_call_co.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.02",
                                      facecolor="#fff5f5", edgecolor=C_K4,
                                      linewidth=1.2, transform=ax_call_co.transAxes))
ax_call_co.text(0.04, 0.93, "Colombia 2018  →  K$_4$",
                fontsize=14, fontweight="bold", color=C_K4,
                transform=ax_call_co.transAxes, va="top")
co_text = (
    "• Six candidates: Petro (left); Fajardo, de la Calle (center);\n"
    "  Duque (right); Vargas Lleras, Ordóñez (further right).\n"
    "• Modularity hovers at 0.15–0.39: the camps' followers cross-talk\n"
    "  enough that community-detection alone reads the conversation as\n"
    "  one ill-separated mass.\n"
    "• $\\lambda_2$ stays $<$1.05 throughout: no convergence to consensus.\n"
    "• But $\\beta_1$ climbs above 1{,}000 and $\\beta_2$ peaks at 57 in\n"
    "  the final month — the irreducible topological signature of three\n"
    "  or more candidate-camps interacting through shared interlocutors.\n"
    "• The same shape across the three independent Colombia 2018 corpora\n"
    "  (β$_2$ peaks: 57, 49, 45). It's the conversation, not the sample."
)
ax_call_co.text(0.04, 0.82, co_text, fontsize=9.2, color=C_TEXT,
                transform=ax_call_co.transAxes, va="top",
                family="sans-serif", linespacing=1.3)

# Canada callout
ax_call_ca = fig.add_subplot(gs[4, 3:6])
ax_call_ca.axis("off")
ax_call_ca.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.02",
                                      facecolor="#f5fafd", edgecolor=C_K3,
                                      linewidth=1.2, transform=ax_call_ca.transAxes))
ax_call_ca.text(0.04, 0.93, "Canada 2021  →  K$_3$",
                fontsize=14, fontweight="bold", color=C_K3,
                transform=ax_call_ca.transAxes, va="top")
ca_text = (
    "• A snap election dominated, in mention volume, by a binary\n"
    "  Liberal–Conservative duel.\n"
    "• NDP, Bloc and Greens are present but structurally minor in the\n"
    "  mention graph.\n"
    "• Comparable network density to Colombia (|V| ≈ 188, |E| ≈ 823).\n"
    "• Modularity rises (0.40+) — communities ARE well-separated, and\n"
    "  classical methods correctly read 'two camps'.\n"
    "• $\\beta_1$ also large (loops between the two camps and satellites).\n"
    "• But $\\beta_2 = 0$ in every single month — no tetrahedral 4-clique\n"
    "  shells, no irreducible higher-order interaction.\n"
    "• That's the K$_3$ disciplinary control: the alphabet does not\n"
    "  trigger K$_4$ where the conversation is genuinely two-pole."
)
ax_call_ca.text(0.04, 0.82, ca_text, fontsize=9.2, color=C_TEXT,
                transform=ax_call_ca.transAxes, va="top",
                family="sans-serif", linespacing=1.3)

# --------- Bottom banner: takeaway ---------
ax_bot = fig.add_subplot(gs[5, :])
ax_bot.axis("off")
ax_bot.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.02",
                                  facecolor="#1a365d", edgecolor="none",
                                  transform=ax_bot.transAxes))
ax_bot.text(0.014, 0.65,
            "Bottom line:  the K$_3$ / K$_4$ distinction is a coordinate the existing toolkit doesn't have.",
            fontsize=12, fontweight="bold", color="white",
            transform=ax_bot.transAxes, va="center")
ax_bot.text(0.014, 0.22,
            "Modularity, efficiency and $\\lambda_2$ tell you whether the conversation is converging.  "
            "$\\beta_2$ tells you how many camps are simultaneously interacting.  "
            "Same data, same monthly windows, same graphs — orthogonal readouts.",
            fontsize=10, color="#e9d8a6",
            transform=ax_bot.transAxes, va="center", style="italic")

# Save
out = os.path.join(HERE, "p15_story_colombia")
fig.savefig(out + ".pdf", bbox_inches="tight", facecolor=C_BG)
fig.savefig(out + ".png", dpi=180, bbox_inches="tight", facecolor=C_BG)
plt.close(fig)
print(f"wrote {out}.png")
