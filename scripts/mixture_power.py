#!/usr/bin/env python3
"""Post hoc (referee R3, F3): power when only a fraction f of the tested stars carry the modulation.
For each f, 2,000 random subsets of stars get their injected window SNR, the rest keep their observed one; mean r and the
fraction of subsets reaching the sample's threshold (permutation null SD from the leave-one-out tables).
-> results/mixture_power.json"""
import json, os, sys, zlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft as B, primary as P
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T0 = 1.6465e-12; C = 2.99792458e18
rng = np.random.default_rng(1213)


def null_sd(rows, n=20000):
    sims = np.zeros(n)
    for _, _, x, cs in rows:
        allv = np.concatenate([[x], cs]); rk = np.array([P.rank(allv[i], np.delete(allv, i)) for i in range(len(allv))])
        sims += rk[rng.integers(0, len(rk), n)]
    sims /= len(rows); return float(sims.std()), sims


def mix(rows, inj, thr, label):
    sd, sims = null_sd(rows)
    r_obs = np.array([P.rank(x, cs) for _, _, x, cs in rows]); r_inj = np.array([P.rank(y, cs) for (_, _, _, cs), y in zip(rows, inj)])
    out = {"label": label, "null_sd": round(sd, 4), "threshold_p": thr}
    for f in (0.1, 0.2, 0.33, 0.5, 1.0):
        ms = []
        for _ in range(2000):
            k = rng.random(len(rows)) < f
            ms.append(np.where(k, r_inj, r_obs).mean())
        ms = np.array(ms); crit = np.quantile(sims, 1 - thr)
        out[f"f={f}"] = {"mean_r": round(float(ms.mean()), 3), "power": round(float((ms >= crit).mean()), 3)}
    return out


def inject_rows(rows_paths, amp, res):
    ys = []
    for path in rows_paths:
        w, fl, iv, m = B.read_any(os.path.join(ROOT, path))
        g = np.random.default_rng([7, zlib.crc32(path.encode())])
        att = np.exp(-2 * np.pi ** 2 * ((C / w) / (2.3548 * res)) ** 2 * T0 ** 2)
        ys.append(B.window_snr(w, fl * (1 + amp * att * np.cos(2 * np.pi * (C / w) * T0 + g.uniform(0, 2 * np.pi))), iv, m)["snr_window"])
    return ys


out = {}
rows = P.build(os.path.join(ROOT, "results/bt_lamost.csv"), os.path.join(ROOT, "results/ctrl_lamost.csv"))
bt = pd.read_csv(os.path.join(ROOT, "results/bt_lamost.csv")).set_index("obsid").path
paths = [bt.loc[o] if isinstance(bt.loc[o], str) else bt.loc[o].iloc[0] for _, o, _, _ in rows]
for amp in (0.005, 0.01):
    out[f"lamost_{amp}"] = mix(rows, inject_rows(paths, amp, 1800), 0.001, f"LAMOST primary, intrinsic {amp}, R=1800")
d = pd.read_csv(os.path.join(ROOT, "results/a5_spectra_snr.csv"))
rep = d[d.role == "bt_rep"].dropna(subset=["snr_window"]).sort_values(["bt_key", "snMedian"], ascending=[True, False]).groupby("bt_key").head(1)
rows5, p5 = [], []
for r in rep.itertuples():
    cs = d[(d.role == "ctrl") & (d.group == r.group)].snr_window.dropna().to_numpy()
    if len(cs) >= 5:
        rows5.append((r.bt_key, r.group, r.snr_window, cs)); p5.append(r.path)
for amp in (0.003, 0.005, 0.01):
    out[f"a5_{amp}"] = mix(rows5, inject_rows(p5, amp, 2000), 0.01, f"A5 repeats, intrinsic {amp}, R=2000")
json.dump(out, open(os.path.join(ROOT, "results/mixture_power.json"), "w"), indent=1)
for k, v in out.items():
    print(k, v["null_sd"], {f: v[f] for f in v if f.startswith("f=")})
