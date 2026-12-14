#!/usr/bin/env python3
"""C5 (FREEZE.md, AMENDMENTS A3): window SNR at the BT16 window and at 20 off-window delays of the same width,
same local-noise rule (A1) and bin-placement rule (A2), for many spectra.

usage: c5_population.py LIST.csv OUT.csv [--nproc N]
Off-window delays: t_c = f * T_MID, f in 20 values linspace(0.60, 1.40, 22) with the two values nearest 1 removed.
"""
import argparse, os, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft as B
T_MID = 0.5 * (B.T_LO + B.T_HI); HW = 0.5 * (B.T_HI - B.T_LO)
F = np.linspace(0.60, 1.40, 22); F = np.sort(F[np.argsort(np.abs(F - 1))[2:]])
CENTRES = np.concatenate([[1.0], F]) * T_MID


def snr_at(t, I, span, lo, hi):
    k0 = int(np.searchsorted(t, lo))
    box = np.zeros(len(t), bool); box[max(k0 - 125, 0):k0 + 125] = True
    noise = box & ~((t > lo - B.T_EXCL) & (t < hi + B.T_EXCL))
    noise[np.where((t >= lo - 0.5 / span) & (t <= hi + 0.5 / span))[0]] = False
    sigma = np.sqrt(np.mean(I[noise] ** 2) / 2.0)
    dt = 1.0 / span
    win = np.where((t >= lo - dt / 2) & (t <= hi + dt / 2))[0]
    return float(I[win].max() / sigma)


def one(path):
    try:
        t, I, span = B.spectrum_fft(*B.read_any(path))
        return [snr_at(t, I, span, c - HW, c + HW) for c in CENTRES], ""
    except Exception as e:
        return [np.nan] * len(CENTRES), str(e)[:120]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("list"); ap.add_argument("out"); ap.add_argument("--nproc", type=int, default=4)
    a = ap.parse_args()
    df = pd.read_csv(a.list)
    with ProcessPoolExecutor(a.nproc) as ex:
        res = list(ex.map(one, df.path, chunksize=50))
    cols = ["snr_win"] + [f"snr_off{j:02d}" for j in range(len(F))]
    out = pd.DataFrame([r[0] for r in res], columns=cols); out["error"] = [r[1] for r in res]
    pd.concat([df.reset_index(drop=True), out], axis=1).to_csv(a.out, index=False)
    pd.DataFrame({"col": cols, "factor": np.concatenate([[1.0], F]), "t_centre": CENTRES}).to_csv(a.out.replace(".csv", "_delays.csv"), index=False)
    print(a.out, len(df), "rows;", int(out.snr_win.isna().sum()), "errors")
