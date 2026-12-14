#!/usr/bin/env python3
"""Window SNR for many spectra, in parallel, streamed (each worker holds one spectrum at a time).

usage: run_snr.py LIST.csv OUT.csv [--mode orig|regrid|noise|inject] [--amp A] [--seed S] [--impl a|b] [--nproc N]
       [--half all|blue|red]
LIST.csv needs a column `path` (any other columns are carried through).
Modes (FREEZE.md): orig = as observed; regrid = C4 (log-lambda grid offset by half a pixel, 1.3e-4 dex step);
noise = C3 (Gaussian noise with the spectrum's own ivar, no stellar lines); inject = C1 (multiply by
1 + A cos(2 pi nu t0 + phi), random phi from the seed and the row index).
"""
import argparse, os, sys, zlib
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
T0 = 1.6465e-12
C_AA = 2.99792458e18


def regrid(w, f, iv, m):
    """C4: resample onto a log-lambda grid with a 1.3e-4 dex step, offset by half a native pixel."""
    good = (iv > 0) & (m == 0)
    lw = np.log10(w)
    new = np.arange(lw[0] + 0.5e-4, lw[-1], 1.3e-4)
    fn = np.interp(new, lw[good], f[good])
    ivn = np.interp(new, lw[good], iv[good])
    return 10 ** new, fn, ivn, np.zeros(len(new), int)


def half(w, f, iv, m, which):
    if which == "blue":
        k = w < 5700
    elif which == "red":
        k = w > 5950
    else:
        return w, f, iv, m
    return w[k], f[k], iv[k], m[k]


RES = 1800.0


def one(args):
    i, path, mode, amp, seed, impl, which, res = args
    global RES; RES = res
    if impl == "b":
        import bt_fft_b as B
        reader = B.read_lamost if "loglam" not in _cols(path) else B.read_sdss
        fn = lambda *a: B.window_snr(*a)
    else:
        import bt_fft as B
        reader = B.read_any
        fn = lambda *a: B.window_snr(*a)
    try:
        w, f, iv, m = reader(path)
        w, f, iv, m = half(w, f, iv, m, which)
        rng = np.random.default_rng([seed, i, zlib.crc32(path.encode())])
        if mode == "regrid":
            w, f, iv, m = regrid(w, f, iv, m)
        elif mode == "noise":
            sig = np.where(iv > 0, 1 / np.sqrt(np.where(iv > 0, iv, 1)), 0)
            f = np.nanmedian(f[iv > 0]) + rng.normal(0, 1, len(f)) * sig
        elif mode == "inject":
            phi = rng.uniform(0, 2 * np.pi)
            f = f * (1 + amp * np.cos(2 * np.pi * (C_AA / w) * T0 + phi))
        elif mode == "inject_lsf":
            # referee R1: intrinsic modulation of amplitude amp, attenuated by a Gaussian LSF of resolving power RES
            phi = rng.uniform(0, 2 * np.pi)
            sig_nu = (C_AA / w) / (2.3548 * RES)
            att = np.exp(-2 * np.pi ** 2 * sig_nu ** 2 * T0 ** 2)
            f = f * (1 + amp * att * np.cos(2 * np.pi * (C_AA / w) * T0 + phi))
        o = fn(w, f, iv, m)
        return i, o["snr_window"], o["t_peak"], ""
    except Exception as e:
        return i, np.nan, np.nan, str(e)[:120]


def _cols(path):
    from astropy.io import fits
    with fits.open(path) as h:
        return [c.lower() for c in h["COADD"].columns.names]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("list"); ap.add_argument("out")
    ap.add_argument("--mode", default="orig"); ap.add_argument("--amp", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=1213); ap.add_argument("--impl", default="a")
    ap.add_argument("--nproc", type=int, default=6); ap.add_argument("--half", default="all")
    ap.add_argument("--res", type=float, default=1800.0)
    a = ap.parse_args()
    df = pd.read_csv(a.list)
    jobs = [(i, p, a.mode, a.amp, a.seed, a.impl, a.half, a.res) for i, p in enumerate(df.path)]
    res = {}
    with ProcessPoolExecutor(a.nproc) as ex:
        for i, s, t, err in ex.map(one, jobs, chunksize=20):
            res[i] = (s, t, err)
    df["snr_window"] = [res[i][0] for i in range(len(df))]
    df["t_peak"] = [res[i][1] for i in range(len(df))]
    df["error"] = [res[i][2] for i in range(len(df))]
    df["mode"], df["amp"], df["impl"], df["half"] = a.mode, a.amp, a.impl, a.half
    df.to_csv(a.out, index=False)
    print(a.out, len(df), "rows;", int(df.snr_window.isna().sum()), "errors; frac>5.5", round(float((df.snr_window > 5.5).mean()), 5))
