"""
Part A summary artifacts:
  - null_summary_table.csv (10 rows)
  - null_summary_plot.png (2-panel: Colombia + Canada, observed β₂ dot vs null distribution)
"""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("/sessions/practical-zealous-gates/mnt/outputs/null_results.json") as f:
    d = json.load(f)

# Build table
rows = []
for k, e in sorted(d.items()):
    rows.append(dict(
        window=k,
        V=e["lcc_V"], E=e["lcc_E"],
        observed=e["observed"],
        null_mean=round(e["null_mean"], 2),
        null_sd=round(e["null_sd"], 2),
        null_p95=e["null_p95"],
        emp_p_one_sided=round(e["emp_p_one_sided"], 4),
        z=round(e["z"], 2),
        exceeds_null=e["exceeds_null"],
    ))
df = pd.DataFrame(rows)
df.to_csv("/sessions/practical-zealous-gates/mnt/outputs/null_summary_table.csv", index=False)
print(df.to_string(index=False))

# Build 2-panel plot
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=False)
for ax, election in zip(axes, ["Colombia 2018", "Canada 2021"]):
    ms = [1, 2, 3, 4, 5]
    positions = []
    samples_list = []
    obs_list = []
    for m in ms:
        e = d[f"{election} m-{m}"]
        samples_list.append(e["null_beta2_samples"])
        obs_list.append(e["observed"])
        positions.append(m)
    parts = ax.violinplot(samples_list, positions=positions, showmeans=False,
                          showextrema=False, showmedians=False, widths=0.7)
    for pc in parts["bodies"]:
        pc.set_facecolor("lightsteelblue")
        pc.set_alpha(0.7)
        pc.set_edgecolor("steelblue")
    # 95th pct band
    p95 = [np.percentile(s, 95) for s in samples_list]
    ax.plot(positions, p95, "^", color="steelblue", markersize=6,
            label="null 95th pct")
    # observed dots
    ax.plot(positions, obs_list, "o", color="crimson", markersize=9,
            markeredgecolor="black", label="observed β₂", zorder=5)
    # significance stars
    for m, e_obs in zip(positions, obs_list):
        e = d[f"{election} m-{m}"]
        if e["exceeds_null"] == "Y":
            ax.text(m, e_obs + 2.5, "*", fontsize=18, ha="center",
                    color="crimson", fontweight="bold")
    ax.set_xticks(ms)
    ax.set_xticklabels([f"m-{m}" for m in ms])
    ax.set_xlabel("months before election")
    ax.set_ylabel("β₂ (raw H₂ bar count)")
    ax.set_title(election)
    ax.legend(loc="upper right", framealpha=0.9, fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0.4, 5.6)

plt.suptitle("Observed β₂ vs configuration-model null (N=1000 rewirings, top-55 LCC)",
             fontsize=11, y=1.02)
plt.tight_layout()
plt.savefig("/sessions/practical-zealous-gates/mnt/outputs/null_summary_plot.png",
            dpi=150, bbox_inches="tight")
print("\nWrote null_summary_table.csv, null_summary_plot.png")
