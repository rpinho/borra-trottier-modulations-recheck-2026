#!/usr/bin/env python3
"""A5 power check (post hoc): inject an intrinsic modulation (Gaussian LSF, R=2000) into each star's best repeat
spectrum, rank against the unchanged same-plate controls. -> results/a5_power.json"""
import json, os, sys, zlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft as B, primary as P
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T0 = 1.6465e-12; C = 2.99792458e18
d = pd.read_csv(os.path.join(ROOT, "results/a5_spectra_snr.csv"))
rep = d[d.role == "bt_rep"].dropna(subset=["snr_window"]).sort_values(["bt_key", "snMedian"], ascending=[True, False]).groupby("bt_key").head(1)
out = {}
for amp in (0.003, 0.005, 0.01):
    rows = []
    for r in rep.itertuples():
        cs = d[(d.role == "ctrl") & (d.group == r.group)].snr_window.dropna().to_numpy()
        if len(cs) < 5:
            continue
        w, f, iv, m = B.read_any(os.path.join(ROOT, r.path))
        rng = np.random.default_rng([1213, zlib.crc32(r.path.encode())])
        att = np.exp(-2 * np.pi ** 2 * ((C / w) / (2.3548 * 2000)) ** 2 * T0 ** 2)
        f = f * (1 + amp * att * np.cos(2 * np.pi * (C / w) * T0 + rng.uniform(0, 2 * np.pi)))
        rows.append((r.bt_key, r.group, B.window_snr(w, f, iv, m)["snr_window"], cs))
    mr, p = P.perm_test(rows)
    out[f"intrinsic_{amp}"] = {"n_stars": len(rows), "mean_r": round(mr, 4), "p_upper": p}
json.dump(out, open(os.path.join(ROOT, "results/a5_power.json"), "w"), indent=1); print(out)
