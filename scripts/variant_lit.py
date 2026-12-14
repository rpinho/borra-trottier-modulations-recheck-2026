#!/usr/bin/env python3
"""Post hoc (referee R2, M1): a 'literal BT16' variant of the statistic: F_lambda, no pixel masking, no trim, sigma from
the fixed 250-bin box holding the peak (peak included, BT16 eq. 2). Re-runs the LAMOST primary and the A5 tests with it.
-> results/variant_lit_summary.json"""
import json, os, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft as B, primary as P
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def lit(path):
    try:
        w, f, iv, m = B.read_any(os.path.join(ROOT, path))
        f = np.where(np.isfinite(f), f, 0.0)
        nu = B.C_AA / w; o = np.argsort(nu); nu, s = nu[o], f[o]
        g = np.linspace(nu[0], nu[-1], B.M); s = np.interp(g, nu, s)
        r = s - np.convolve(s, np.ones(B.SMOOTH) / B.SMOOTH, mode="same")
        span = (g[-1] - g[0]) * len(r) / (len(r) - 1); I = np.abs(np.fft.rfft(r)); t = np.arange(len(I)) / span
        dt = 1 / span; win = np.where((t >= B.T_LO - dt / 2) & (t <= B.T_HI + dt / 2))[0]; k = win[np.argmax(I[win])]
        b0 = (k // 250) * 250
        return float(I[k] / np.sqrt((I[b0:b0 + 250] ** 2).sum() / 500))
    except Exception:
        return np.nan


def col(paths):
    with ProcessPoolExecutor(4) as ex:
        return list(ex.map(lit, paths, chunksize=20))


if __name__ == "__main__":
    out = {}
    sd = pd.read_csv(os.path.join(ROOT, "results/c2_bt_sdss.csv")); v = np.array(col(sd.path))
    out["sdss_bt16_originals"] = {"n": int(np.isfinite(v).sum()), "median": round(float(np.nanmedian(v)), 3), "gt5": int((v > 5).sum()), "gt5.5": int((v > 5.5).sum()),
                                 "spearman_vs_bt16_quoted": float(pd.Series(v).corr(sd.fft_snr, method="spearman"))}
    S = "/private/tmp/claude-501/s/800384004026/scratchpad" if os.path.isdir("/private/tmp/claude-501/s/800384004026/scratchpad") else ROOT
    bt = pd.read_csv(os.path.join(ROOT, "results/bt_lamost.csv")); bt["snr_window"] = col(bt.path)
    ct = pd.read_csv(os.path.join(ROOT, "results/ctrl_lamost.csv")); ct["snr_window"] = col(ct.path)
    bt.to_csv(os.path.join(ROOT, "results/variant_lit_bt_lamost.csv"), index=False); ct.to_csv(os.path.join(ROOT, "results/variant_lit_ctrl_lamost.csv"), index=False)
    out["lamost_primary"] = P.summary(P.build(os.path.join(ROOT, "results/variant_lit_bt_lamost.csv"), os.path.join(ROOT, "results/variant_lit_ctrl_lamost.csv")), "lamost_primary_literal_variant")
    d = pd.read_csv(os.path.join(ROOT, "results/a5_spectra_snr.csv")); u = d.path.unique(); m = dict(zip(u, col(u))); d["snr_window"] = d.path.map(m)
    d.to_csv(os.path.join(ROOT, "results/variant_lit_a5.csv"), index=False)
    for role in ("bt_orig", "bt_rep"):
        t = d[d.role == role].dropna(subset=["snr_window"]).sort_values(["bt_key", "snMedian"], ascending=[True, False]).groupby("bt_key").head(1)
        rows = [(r.bt_key, r.group, r.snr_window, d[(d.role == "ctrl") & (d.group == r.group)].snr_window.dropna().to_numpy()) for r in t.itertuples()]
        rows = [x for x in rows if len(x[3]) >= 5]
        mr, p = P.perm_test(rows); x = np.array([a[2] for a in rows])
        out[f"a5_{role}"] = {"n": len(rows), "mean_r": round(mr, 4), "p_upper": p, "median_snr": round(float(np.median(x)), 3), "gt5": int((x > 5).sum())}
    json.dump(out, open(os.path.join(ROOT, "results/variant_lit_summary.json"), "w"), indent=1, default=str); print(json.dumps(out, indent=1, default=str))
