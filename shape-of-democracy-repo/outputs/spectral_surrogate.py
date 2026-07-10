"""
Part B: spectrum-preserving surrogate (in-data version).

For each of Colombia m-2 and Canada m-1 (using the same top-55 LCC and same
degree-preserving rewiring generator as Part A), generate N=1000 surrogates
and compute per surrogate:
  - modularity (greedy Newman via networkx greedy_modularity_communities)
  - global_efficiency (networkx global_efficiency)
  - lambda_2 (second eigenvalue of row-normalised Laplacian D^-1 A)
  - beta_2 (identical to Part A pipeline)

Then regress beta_2 on the (modularity, efficiency, lambda_2) trio. Report
R^2 and residual variance. Search for matched-trio pairs (two surrogates
with similar Cardenas-Sanchez trio but different beta_2) to demonstrate
in-data spectrum-vs-topology dissociation, which replaces the intro
cospectral-existence sentence.

Resumable: writes surrogate_partial_{election}_m{m}.npz every 50 samples.
"""
import os
import sys
import json
import time
import pickle
import numpy as np
import pandas as pd
import networkx as nx
from ripser import ripser
from networkx.algorithms.community import greedy_modularity_communities

print("=== ENVIRONMENT ===")
import ripser as _rp
print(f"python:   {sys.version.split()[0]}")
print(f"ripser:   {_rp.__version__}")
print(f"networkx: {nx.__version__}")
print(f"numpy:    {np.__version__}")
print()

SEED = 20260710
np.random.seed(SEED)


def modularity(G):
    if G.number_of_edges() == 0 or G.number_of_nodes() < 2:
        return float("nan")
    try:
        comms = greedy_modularity_communities(G)
        from networkx.algorithms.community.quality import modularity as _mod
        return float(_mod(G, comms))
    except Exception:
        return float("nan")


def efficiency(G):
    if G.number_of_nodes() < 2:
        return float("nan")
    try:
        return float(nx.global_efficiency(G))
    except Exception:
        return float("nan")


def lambda2_rownorm(G):
    """Second eigenvalue of row-normalised Laplacian L = I - D^-1 A.
    (Standard spectral-clustering Laplacian; second-smallest is 'Fiedler'
    for that normalisation.) Returns nan on disconnected or trivial graphs."""
    if G.number_of_nodes() < 3:
        return float("nan")
    A = nx.to_numpy_array(G, weight=None)
    d = A.sum(axis=1)
    if (d == 0).any():
        return float("nan")
    L = np.eye(A.shape[0]) - (A / d[:, None])
    eig = np.linalg.eigvals(L)
    eig = np.sort(eig.real)
    return float(eig[1])


def beta2_p15(Gs):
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


def rewire_and_lcc(G_obs, n_swaps, seed):
    R = G_obs.copy()
    try:
        nx.double_edge_swap(R, nswap=n_swaps, max_tries=n_swaps * 20, seed=seed)
    except nx.NetworkXAlgorithmError:
        pass
    comps = sorted(nx.connected_components(R), key=len, reverse=True)
    if not comps:
        return R
    return R.subgraph(comps[0]).copy()


TARGETS = [("Colombia 2018", 2), ("Canada 2021", 1)]
N_SURR = 1000


def run(election, m):
    cache_path = f"/sessions/practical-zealous-gates/mnt/outputs/lcc_cache_{election}_m{m}.pkl"
    with open(cache_path, "rb") as f:
        G_obs = pickle.load(f)
    print(f"\n=== {election} m-{m}: |V|={G_obs.number_of_nodes()}, "
          f"|E|={G_obs.number_of_edges()} ===", flush=True)
    n_swaps = max(10 * G_obs.number_of_edges(), 100)

    partial_path = (f"/sessions/practical-zealous-gates/mnt/outputs/"
                    f"surrogate_partial_{election}_m{m}.npz")

    if os.path.exists(partial_path):
        prev = np.load(partial_path)
        done = int(prev["n_done"])
        mod_arr = np.full(N_SURR, np.nan); mod_arr[:done] = prev["modularity"][:done]
        eff_arr = np.full(N_SURR, np.nan); eff_arr[:done] = prev["efficiency"][:done]
        lam_arr = np.full(N_SURR, np.nan); lam_arr[:done] = prev["lambda2"][:done]
        b2_arr  = np.full(N_SURR, np.nan); b2_arr[:done]  = prev["beta2"][:done]
        print(f"  resume: found {done} samples", flush=True)
    else:
        done = 0
        mod_arr = np.full(N_SURR, np.nan)
        eff_arr = np.full(N_SURR, np.nan)
        lam_arr = np.full(N_SURR, np.nan)
        b2_arr  = np.full(N_SURR, np.nan)

    # observed
    obs_mod = modularity(G_obs)
    obs_eff = efficiency(G_obs)
    obs_lam = lambda2_rownorm(G_obs)
    obs_b2 = beta2_p15(G_obs)
    print(f"  observed: mod={obs_mod:.3f}, eff={obs_eff:.3f}, "
          f"lambda2={obs_lam:.3f}, beta2={obs_b2}", flush=True)

    t0 = time.time()
    for i in range(done, N_SURR):
        R = rewire_and_lcc(G_obs, n_swaps, seed=SEED + 1 + i)
        mod_arr[i] = modularity(R)
        eff_arr[i] = efficiency(R)
        lam_arr[i] = lambda2_rownorm(R)
        b2_arr[i]  = beta2_p15(R)
        if (i + 1) % 50 == 0:
            np.savez(partial_path,
                     n_done=np.int64(i + 1),
                     modularity=mod_arr,
                     efficiency=eff_arr,
                     lambda2=lam_arr,
                     beta2=b2_arr)
            print(f"    {i+1}/{N_SURR} in {time.time()-t0:.1f}s "
                  f"(mean beta2={np.nanmean(b2_arr[:i+1]):.2f})",
                  flush=True)
    np.savez(partial_path,
             n_done=np.int64(N_SURR),
             modularity=mod_arr,
             efficiency=eff_arr,
             lambda2=lam_arr,
             beta2=b2_arr)

    # OLS regression
    X = np.column_stack([mod_arr, eff_arr, lam_arr])
    y = b2_arr.copy()
    keep = np.isfinite(X).all(axis=1) & np.isfinite(y)
    Xk = X[keep]; yk = y[keep]
    Xk1 = np.column_stack([np.ones(Xk.shape[0]), Xk])
    coef, *_ = np.linalg.lstsq(Xk1, yk, rcond=None)
    yhat = Xk1 @ coef
    ss_res = float(((yk - yhat) ** 2).sum())
    ss_tot = float(((yk - yk.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    res_var = float(np.var(yk - yhat, ddof=1))

    # matched-trio pair search: find pair (i, j) minimising trio distance
    # while maximising |beta2_i - beta2_j|.
    from scipy.spatial import cKDTree
    trio_std = (Xk - Xk.mean(axis=0)) / Xk.std(axis=0, ddof=1)
    tree = cKDTree(trio_std)
    # For each point, find its 20 nearest neighbours in trio-space;
    # among those, pick the one with largest |beta2| gap.
    best_gap = 0.0; best_pair = None; best_dist = None
    for i in range(trio_std.shape[0]):
        dd, ii = tree.query(trio_std[i], k=21)  # includes self
        for k in range(1, len(ii)):
            j = int(ii[k])
            gap = abs(yk[i] - yk[j])
            if gap > best_gap:
                best_gap = gap
                best_pair = (i, j)
                best_dist = float(dd[k])

    result = dict(
        election=election, month_before=m,
        lcc_V=int(G_obs.number_of_nodes()),
        lcc_E=int(G_obs.number_of_edges()),
        observed=dict(modularity=obs_mod, efficiency=obs_eff,
                      lambda2=obs_lam, beta2=int(obs_b2)),
        n_surrogates=int(keep.sum()),
        regression=dict(coef_intercept=float(coef[0]),
                        coef_modularity=float(coef[1]),
                        coef_efficiency=float(coef[2]),
                        coef_lambda2=float(coef[3]),
                        R_squared=float(r2),
                        residual_variance=res_var,
                        residual_sd=float(np.sqrt(res_var))),
        beta2_summary=dict(mean=float(np.mean(yk)),
                           sd=float(np.std(yk, ddof=1)),
                           min=int(np.min(yk)), max=int(np.max(yk))),
        matched_pair=None,
    )
    if best_pair is not None:
        i, j = best_pair
        result["matched_pair"] = dict(
            surrogate_i=int(i), surrogate_j=int(j),
            trio_distance_zscored=best_dist,
            trio_i=dict(modularity=float(Xk[i, 0]),
                        efficiency=float(Xk[i, 1]),
                        lambda2=float(Xk[i, 2]),
                        beta2=int(yk[i])),
            trio_j=dict(modularity=float(Xk[j, 0]),
                        efficiency=float(Xk[j, 1]),
                        lambda2=float(Xk[j, 2]),
                        beta2=int(yk[j])),
            beta2_gap=int(best_gap),
        )
    print(f"  R2 = {r2:.3f}, residual sd = {np.sqrt(res_var):.2f}, "
          f"matched-pair beta2 gap = {best_gap:.0f} "
          f"at trio-distance {best_dist:.3f}" if best_pair else
          f"  R2 = {r2:.3f}, residual sd = {np.sqrt(res_var):.2f}",
          flush=True)
    return result


def main():
    args = sys.argv[1:]
    ledger_path = "/sessions/practical-zealous-gates/mnt/outputs/surrogate_results.json"
    if os.path.exists(ledger_path):
        with open(ledger_path) as f:
            ledger = json.load(f)
    else:
        ledger = {}

    scope = TARGETS
    if args:
        # allow "Colombia 2018" or "Canada 2021" restriction
        scope = [(e, m) for (e, m) in TARGETS if e == args[0]]

    for election, m in scope:
        key = f"{election} m-{m}"
        # allow resume from partial: check if fully done
        partial_path = (f"/sessions/practical-zealous-gates/mnt/outputs/"
                        f"surrogate_partial_{election}_m{m}.npz")
        if key in ledger and os.path.exists(partial_path):
            prev = np.load(partial_path)
            if int(prev["n_done"]) >= N_SURR:
                print(f"{key}: already fully done, skipping")
                continue
        result = run(election, m)
        ledger[key] = result
        with open(ledger_path, "w") as f:
            json.dump(ledger, f, indent=2)


if __name__ == "__main__":
    main()
