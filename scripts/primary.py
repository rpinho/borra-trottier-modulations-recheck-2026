#!/usr/bin/env python3
"""Primary statistic (FREEZE.md): for each matched BT16 star (best-S/N(g) LAMOST spectrum, S/N(g) >= 10, >= 20
controls), r = fraction of its controls with lower window SNR (ties count half). Test mean(r) > 0.5 with 100,000
permutations that swap the star with one of its controls at random. Also the secondary tests.

usage: primary.py BT_SNR.csv CTRL_SNR.csv OUT_prefix [--seed 1213]
BT_SNR.csv: run_snr.py output on the BT16 LAMOST list (columns bt_key, obsid, snrg, snr_window).
CTRL_SNR.csv: run_snr.py output on the control list (columns obsid, snr_window); the star-control mapping comes from
data/controls_matched.csv.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def build(bt_csv, ctrl_csv, best_only=True):
    bt = pd.read_csv(bt_csv)
    ctrl = pd.read_csv(ctrl_csv)[["obsid", "snr_window"]].drop_duplicates("obsid").set_index("obsid").snr_window
    cm = pd.read_csv(os.path.join(ROOT, "data", "controls_matched.csv"))
    if best_only:
        bt = bt.sort_values(["bt_key", "snrg", "obsid"], ascending=[True, False, True]).groupby("bt_key").head(1)
    bt = bt[(bt.snrg >= 10) & bt.snr_window.notna()]
    rows = []
    for r in bt.itertuples():
        cs = ctrl.reindex(cm[cm.bt_key == r.bt_key].obsid).dropna().to_numpy()
        if len(cs) < 20:
            continue
        rows.append((r.bt_key, r.obsid, r.snr_window, cs))
    return rows


def rank(x, cs):
    return (np.sum(cs < x) + 0.5 * np.sum(cs == x)) / len(cs)


def perm_test(rows, n=100_000, seed=1213):
    rng = np.random.default_rng(seed)
    obs = np.mean([rank(x, cs) for _, _, x, cs in rows])
    # precompute, for each star, the rank of every member (star + controls) among the other members
    tabs = []
    for _, _, x, cs in rows:
        allv = np.concatenate([[x], cs])
        rk = np.array([rank(allv[i], np.delete(allv, i)) for i in range(len(allv))])
        tabs.append(rk)
    sims = np.zeros(n)
    for rk in tabs:
        sims += rk[rng.integers(0, len(rk), n)]
    sims /= len(tabs)
    p = (1 + np.sum(sims >= obs)) / (n + 1)
    return float(obs), float(p)


def summary(rows, label, seed=1213):
    mean_r, p = perm_test(rows, seed=seed)
    x = np.array([v for _, _, v, _ in rows]); c = np.concatenate([cs for *_, cs in rows])
    det_bt, det_c = int((x > 5.5).sum()), int((c > 5.5).sum())
    fisher = stats.fisher_exact([[det_bt, len(x) - det_bt], [det_c, len(c) - det_c]], alternative="greater")[1]
    return {"label": label, "n_stars": len(rows), "n_controls": int(len(c)), "mean_r": round(mean_r, 4), "p_perm": p,
            "median_snr_bt": round(float(np.median(x)), 3), "median_snr_ctrl": round(float(np.median(c)), 3),
            "det_bt": det_bt, "det_ctrl": det_c, "frac_det_bt": det_bt / len(x), "frac_det_ctrl": det_c / len(c),
            "fisher_p": float(fisher), "decision_p_lt_0.001": bool(p < 0.001)}


def all_spectra(bt_csv, ctrl_csv, n=100_000, seed=1213):
    """AMENDMENTS A3: every spectrum (S/N(g) >= 10) of a star ranked against its controls; star r = mean over its
    spectra; null: each spectrum's rank drawn from the leave-one-out ranks of the star's member set."""
    bt = pd.read_csv(bt_csv); bt = bt[(bt.snrg >= 10) & bt.snr_window.notna()]
    ctrl = pd.read_csv(ctrl_csv)[["obsid", "snr_window"]].drop_duplicates("obsid").set_index("obsid").snr_window
    cm = pd.read_csv(os.path.join(ROOT, "data", "controls_matched.csv"))
    rng = np.random.default_rng(seed); obs = []; sims = np.zeros(n); nspec = 0
    for key, g in bt.groupby("bt_key"):
        cs = ctrl.reindex(cm[cm.bt_key == key].obsid).dropna().to_numpy()
        if len(cs) < 20:
            continue
        obs.append(np.mean([rank(x, cs) for x in g.snr_window])); nspec += len(g)
        rk = np.array([rank(cs[i], np.delete(cs, i)) for i in range(len(cs))])
        sims += rk[rng.integers(0, len(rk), (n, len(g)))].mean(axis=1)
    sims /= len(obs); m = float(np.mean(obs))
    return {"label": "all_spectra", "n_stars": len(obs), "n_spectra": nspec, "mean_r": round(m, 4),
            "p_perm": float((1 + np.sum(sims >= m)) / (n + 1)), "p_low_side": float((1 + np.sum(sims <= m)) / (n + 1))}


if __name__ == "__main__":
    if sys.argv[1] == "--all-spectra":
        res = all_spectra(*sys.argv[2:4]); json.dump(res, open(sys.argv[4] + ".json", "w"), indent=1)
        print(json.dumps(res, indent=1)); sys.exit()
    bt_csv, ctrl_csv, out = sys.argv[1:4]
    rows = build(bt_csv, ctrl_csv)
    res = summary(rows, os.path.basename(out))
    pd.DataFrame([(k, o, x, rank(x, cs), len(cs)) for k, o, x, cs in rows],
                 columns=["bt_key", "obsid", "snr_window", "r", "n_controls"]).to_csv(out + "_per_star.csv", index=False)
    json.dump(res, open(out + ".json", "w"), indent=1)
    print(json.dumps(res, indent=1))
