#!/usr/bin/env python3
"""A4: DESI DR1 test. Step 1 picks controls by S/N only (no window statistic); step 2 computes window SNR and tests.
usage: desi_run.py  -> data/desi/controls.csv, results/a4_desi_*.csv/json
"""
import json, os, sys, zlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft as B, primary as P
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data", "desi"); T0 = 1.6465e-12; C_AA = 2.99792458e18


def load(sid):
    z = np.load(os.path.join(D, "spec", sid + ".npz"))
    return z["wavelength"], z["flux"].astype(float), z["ivar"].astype(float), z["mask"]


def sn(sid):
    try:
        w, f, iv, m = load(sid)
    except FileNotFoundError:
        return np.nan
    k = (w > 5500) & (w < 6500) & (iv > 0) & (m == 0)
    return float(np.median(f[k] * np.sqrt(iv[k]))) if k.sum() > 100 else np.nan


def snr(sid, amp=0.0, res=2000.0, seed=1213):
    w, f, iv, m = load(sid)
    if amp > 0:
        rng = np.random.default_rng([seed, zlib.crc32(sid.encode())])
        att = np.exp(-2 * np.pi ** 2 * ((C_AA / w) / (2.3548 * res)) ** 2 * T0 ** 2)
        f = f * (1 + amp * att * np.cos(2 * np.pi * (C_AA / w) * T0 + rng.uniform(0, 2 * np.pi)))
    try:
        return B.window_snr(w, f, iv, m)["snr_window"]
    except Exception:
        return np.nan


def main():
    bt = pd.read_csv(os.path.join(D, "bt_meta.csv")); cand = pd.read_csv(os.path.join(D, "cand_meta.csv"))
    bt["sn"] = [sn(s) for s in bt.sparcl_id]; cand["sn"] = [sn(s) for s in cand.sparcl_id]
    rows, drop = [], []
    for b in bt.itertuples():
        if not (b.sn >= 5):
            drop.append((b.bt_key, "BT S/N < 5 or missing")); continue
        c = cand[(cand.bt_key == b.bt_key) & cand.sn.notna()]
        c = c[(c.sn / b.sn >= 0.67) & (c.sn / b.sn <= 1.5)]
        c = c.assign(d=np.abs(np.log10(c.sn / b.sn))).sort_values(["d", "targetid"]).head(20)
        if len(c) < 10:
            drop.append((b.bt_key, f"only {len(c)} controls")); continue
        rows.append(c)
    ctrl = pd.concat(rows); ctrl.to_csv(os.path.join(D, "controls.csv"), index=False)
    bt.to_csv(os.path.join(D, "bt_meta_sn.csv"), index=False)
    print("dropped:", drop)   # controls fixed before any window statistic below
    keep = bt[bt.bt_key.isin(ctrl.bt_key)].copy()
    keep["snr_window"] = [snr(s) for s in keep.sparcl_id]
    ctrl["snr_window"] = [snr(s) for s in ctrl.sparcl_id]
    keep.to_csv(os.path.join(ROOT, "results/a4_desi_bt.csv"), index=False); ctrl.to_csv(os.path.join(ROOT, "results/a4_desi_ctrl.csv"), index=False)

    def mk(xcol):
        return [(r.bt_key, r.sparcl_id, getattr(r, xcol), ctrl[ctrl.bt_key == r.bt_key].snr_window.dropna().to_numpy()) for r in keep.itertuples()]

    def summ(rows, label):
        m, p = P.perm_test(rows); _, plo = P.perm_test([(a, b, -x, -cs) for a, b, x, cs in rows])
        x = np.array([v for _, _, v, _ in rows]); c = np.concatenate([cs for *_, cs in rows])
        return {"label": label, "n_stars": len(rows), "n_controls": int(len(c)), "mean_r": round(m, 4), "p_upper": p, "p_lower": plo,
                "median_snr_bt": round(float(np.median(x)), 3), "median_snr_ctrl": round(float(np.median(c)), 3),
                "bt_gt5.5": int((x > 5.5).sum()), "ctrl_gt5.5": int((c > 5.5).sum())}
    out = {"dropped": drop, "A4_primary": summ(mk("snr_window"), "DESI DR1, BT16 vs 20 S/N-matched same-subtype controls")}
    for a in (0.003, 0.005, 0.01):
        keep[f"inj{int(a*1000)}"] = [snr(s, amp=a) for s in keep.sparcl_id]
        out[f"power_intrinsic_{a}"] = summ(mk(f"inj{int(a*1000)}"), f"power: BT16 x intrinsic {a}, R=2000")
    out["decision_p_lt_0.01"] = bool(out["A4_primary"]["p_upper"] < 0.01)
    json.dump(out, open(os.path.join(ROOT, "results/a4_desi_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
