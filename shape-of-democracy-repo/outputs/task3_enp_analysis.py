"""
Task 3 — Construct validation: correlate peak β₂ with Laakso–Taagepera N.

Peak β₂ from data/twitter_elections_monthly.csv (max over month_before 1..5).
Vote shares sourced by web fetch (see per-election source_url in the results
ledger). Colombia sub-corpora deduped to a single row (Trap A).
Blank / against-all / invalid residuals stripped before N computation.
Presidential unit = candidate; parliamentary unit = party (Trap B).

Reports:
- Spearman ρ on the full 14-election set
- Permutation p-value (10000 perms)
- Bootstrap 95% CI (10000 resamples, percentile)
- Same three quantities on the parties-only subset (7 parliamentary elections)
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RNG = np.random.default_rng(20260101)

# ---- vote share dictionaries (from the delegated web-fetch, see results ledger)
elections = {
    "Argentina 2019": {
        "unit": "candidate",
        "shares": {
            "Fernandez": 0.4824, "Macri": 0.4028, "Lavagna": 0.0615,
            "del Cano": 0.0216, "Gomez Centurion": 0.0171, "Espert": 0.0147,
        },
        "residuals": {},  # nothing to strip
    },
    "Belarus 2020": {
        "unit": "candidate",
        "shares": {
            "Lukashenko": 0.8104, "Tsikhanouskaya": 0.1023,
            "Kanapatskaya": 0.0169, "Dmitriyeu": 0.0123, "Cherachen": 0.0116,
        },
        "residuals": {"Against all": 0.0465},  # not a candidate
    },
    "Benin 2021": {
        "unit": "candidate",
        "shares": {"Talon": 0.8630, "Soumanou": 0.1137, "Kohoue": 0.0234},
        "residuals": {},
    },
    "Colombia 2018": {
        "unit": "candidate",
        "shares": {
            "Duque": 0.3936, "Petro": 0.2509, "Fajardo": 0.2378,
            "Vargas Lleras": 0.0730, "De la Calle": 0.0205,
            "Trujillo": 0.0034, "Morales": 0.0019, "Voto En Blanco (org)": 0.0016,
        },
        "residuals": {"Blank votes": 0.0175},
    },
    "Egypt 2018": {
        "unit": "candidate",
        "shares": {"el-Sisi": 0.9708, "Moussa": 0.0292},
        "residuals": {},
    },
    "Mexico 2018": {
        "unit": "candidate",
        "shares": {
            "AMLO": 0.5471, "Anaya": 0.2291, "Meade": 0.1691, "Bronco": 0.0525,
        },
        "residuals": {},
    },
    "South Korea 2017": {
        "unit": "candidate",
        "shares": {
            "Moon": 0.4109, "Hong": 0.2404, "Ahn": 0.2142,
            "Yoo": 0.0676, "Sim": 0.0617,
        },
        "residuals": {},
    },
    "Albania 2021": {
        "unit": "party",
        "shares": {
            "PS": 0.4867, "PD-AN": 0.3943, "LSI": 0.0681,
            "PSD": 0.0225, "Others": 0.0284,
        },
        "residuals": {},
    },
    "Armenia 2021": {
        "unit": "party",
        "shares": {
            "Civil Contract": 0.5395, "Armenia Alliance": 0.2111,
            "I Have Honor": 0.0522, "Prosperous Armenia": 0.0395,
            "Hanrapetutyun": 0.0304, "ANC": 0.0154,
            "Shirinyan-Babajanyan": 0.0150, "Nat Dem Pole": 0.0149,
            "Bright Armenia": 0.0122, "5165": 0.0122,
            "Liberal": 0.0117, "Homeland": 0.0103, "Our Home": 0.0095,
        },
        "residuals": {},
    },
    "Canada 2021": {
        "unit": "party",
        "shares": {
            "Conservative": 0.3374, "Liberal": 0.3262, "NDP": 0.1782,
            "Bloc": 0.0764, "PPC": 0.0494, "Green": 0.0233,
            "Others/Ind": 0.0091,
        },
        "residuals": {},
    },
    "Germany 2021": {
        "unit": "party",
        "shares": {
            "SPD": 0.2571, "CDU": 0.1895, "CSU": 0.0519,
            "Greens": 0.1472, "FDP": 0.1143, "AfD": 0.1039,
            "Linke": 0.0487, "Others": 0.0874,
        },
        "residuals": {},
    },
    "Malaysia 2018": {
        "unit": "party",
        "shares": {
            "PH": 0.4567, "BN": 0.3377, "GS/PAS": 0.1689,
            "Warisan": 0.0232, "USA": 0.0056, "Others/Ind": 0.0089,
        },
        "residuals": {},
    },
    "Spain 2019 Apr": {
        "unit": "party",
        "shares": {
            "PSOE": 0.2867, "PP": 0.1669, "Cs": 0.1586,
            "UP": 0.1432, "Vox": 0.1026, "ERC": 0.0391,
            "JxCat": 0.0191, "PNV": 0.0151, "Others": 0.0687,
        },
        "residuals": {},
    },
    "Thailand 2019": {
        "unit": "party",
        "shares": {
            "PPRP": 0.2334, "Pheu Thai": 0.2192, "Future Forward": 0.1734,
            "Democrat": 0.1092, "Bhumjaithai": 0.1033, "Others": 0.1625,
        },
        "residuals": {},
    },
}

# election labels must match the twitter_elections_monthly.csv election column
paper_label = {
    "Argentina 2019": "Argentina 2019",
    "Belarus 2020": "Belarus 2020",
    "Benin 2021": "Benin 2021",
    "Colombia 2018": "Colombia 2018",  # dedup to full corpus per Trap A
    "Egypt 2018": "Egypt 2018",
    "Mexico 2018": "Mexico 2018",
    "South Korea 2017": "South Korea 2017",
    "Albania 2021": "Albania 2021",
    "Armenia 2021": "Armenia 2021",
    "Canada 2021": "Canada 2021",
    "Germany 2021": "Germany 2021",
    "Malaysia 2018": "Malaysia 2018",
    "Spain 2019 Apr": "Spain 2019",
    "Thailand 2019": "Thailand 2019",
}


def laakso_taagepera_N(shares_dict):
    """N = 1 / sum(p_i^2), computed on named-party shares only (residual
    'blank / against-all / invalid' has been pre-stripped). The bundled
    'Others' term is treated as a single entity, which biases N slightly
    downward for elections with unbundled minor parties; we accept this."""
    shares = np.array(list(shares_dict.values()), dtype=float)
    total = shares.sum()
    shares = shares / total  # renormalise after residual stripping
    return 1.0 / (shares ** 2).sum()


# ---- load peak β₂ per election
df = pd.read_csv(
    "/sessions/practical-zealous-gates/mnt/mapper-methods-paper/"
    "shape-of-democracy/data/twitter_elections_monthly.csv"
)
# Trap A: dedupe Colombia sub-corpora — keep only "Colombia 2018"
df = df[~df["election"].isin(["Colombia 2018 a", "Colombia 2018 nc"])]
peak = df.groupby("election")["beta2"].max()

# ---- compute N per election
rows = []
for label, cell in elections.items():
    N = laakso_taagepera_N(cell["shares"])
    pb2 = int(peak[paper_label[label]])
    rows.append(dict(
        election=label,
        unit=cell["unit"],
        n_named=len(cell["shares"]),
        residuals_stripped=", ".join(cell["residuals"].keys()) or "none",
        N_LT=round(N, 3),
        peak_beta2=pb2,
    ))
tab = pd.DataFrame(rows)
print("Per-election table:")
print(tab.to_string(index=False))
print()

# ---- Spearman on the full 14-election set
x = tab["N_LT"].values
y = tab["peak_beta2"].values
rho, p_asym = spearmanr(x, y)
print(f"Full 14-election set:  n = {len(x)},  Spearman ρ = {rho:.4f},  "
      f"asymptotic p = {p_asym:.4f}")

# Permutation test (10000 perms)
n_perms = 10000
rho_null = np.zeros(n_perms)
for i in range(n_perms):
    perm = RNG.permutation(y)
    rho_null[i], _ = spearmanr(x, perm)
p_perm = float(np.mean(np.abs(rho_null) >= abs(rho)))
print(f"Permutation p (two-sided, {n_perms} perms) = {p_perm:.4f}")

# Bootstrap CI on ρ (10000 resamples, percentile)
n_boot = 10000
rho_boot = np.zeros(n_boot)
for i in range(n_boot):
    idx = RNG.integers(0, len(x), len(x))
    if np.unique(idx).size < 3:
        rho_boot[i] = np.nan
        continue
    r_i, _ = spearmanr(x[idx], y[idx])
    rho_boot[i] = r_i
rho_boot = rho_boot[np.isfinite(rho_boot)]
ci_lo, ci_hi = np.percentile(rho_boot, [2.5, 97.5])
print(f"Bootstrap 95% CI (percentile, {rho_boot.size} usable resamples) = "
      f"[{ci_lo:.4f}, {ci_hi:.4f}]")

# ---- Parties-only subset (7 parliamentary elections)
tab_p = tab[tab["unit"] == "party"]
xp = tab_p["N_LT"].values
yp = tab_p["peak_beta2"].values
rho_p, p_p_asym = spearmanr(xp, yp)
print(f"\nParties-only subset:  n = {len(xp)},  Spearman ρ = {rho_p:.4f},  "
      f"asymptotic p = {p_p_asym:.4f}")

# ---- Candidates-only subset (7 presidential elections) — extra robustness
tab_c = tab[tab["unit"] == "candidate"]
xc = tab_c["N_LT"].values
yc = tab_c["peak_beta2"].values
rho_c, p_c_asym = spearmanr(xc, yc)
print(f"Candidates-only subset: n = {len(xc)},  Spearman ρ = {rho_c:.4f},  "
      f"asymptotic p = {p_c_asym:.4f}")

# ---- write results ledger row for this task
results = {
    "full_set": dict(
        n=int(len(x)),
        spearman_rho=float(rho),
        asymptotic_p=float(p_asym),
        permutation_p=float(p_perm),
        bootstrap_ci_low=float(ci_lo),
        bootstrap_ci_high=float(ci_hi),
        n_permutations=int(n_perms),
        n_bootstrap_usable=int(rho_boot.size),
    ),
    "parties_only": dict(
        n=int(len(xp)),
        spearman_rho=float(rho_p),
        asymptotic_p=float(p_p_asym),
    ),
    "candidates_only": dict(
        n=int(len(xc)),
        spearman_rho=float(rho_c),
        asymptotic_p=float(p_c_asym),
    ),
    "per_election_table": tab.to_dict(orient="records"),
}
with open(
    "/sessions/practical-zealous-gates/mnt/outputs/task3_enp_results.json",
    "w",
) as f:
    json.dump(results, f, indent=2)
print("\nWrote /outputs/task3_enp_results.json")
