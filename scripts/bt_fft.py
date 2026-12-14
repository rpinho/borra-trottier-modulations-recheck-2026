#!/usr/bin/env python3
"""Borra & Trottier (2016) Fourier pipeline, implementation A (FREEZE.md "Pipeline").

window_snr(wave_vac, flux, ivar, mask) -> dict(snr_window, t_peak, sigma, n, span)
usage: bt_fft.py FILE [FILE ...]   (LAMOST .fits.gz or SDSS spec-*.fits; prints CSV)
"""
import sys
import numpy as np
from astropy.io import fits

C_AA = 2.99792458e18          # speed of light in Angstrom/s
M = 3900                      # equal-frequency samples (BT16)
SMOOTH = int(round(0.025 * M))  # 97: moving average length, 2.5% of M (Borra 2013)
TRIM = 49
T_LO, T_HI = 1.6453e-12, 1.6474e-12   # BT16 window (s)
T_EXCL = 0.03e-12             # bins within this of the window are left out of sigma
N_MIN = 250                   # BT16 statistic uses N > 250


def clean(wave, flux, ivar, mask):
    """Step 1: drop ivar<=0 or masked pixels, interpolate flux across them."""
    good = np.isfinite(flux) & np.isfinite(wave) & (ivar > 0) & (mask == 0)
    if good.sum() < 0.5 * len(flux):
        raise ValueError(f"only {good.sum()} of {len(flux)} good pixels")
    f = flux.astype(float).copy()
    f[~good] = np.interp(wave[~good], wave[good], flux[good])
    return f


def spectrum_fft(wave, flux, ivar, mask):
    f_lam = clean(wave, flux, ivar, mask)
    nu = C_AA / wave                              # step 2
    f_nu = f_lam * wave ** 2
    order = np.argsort(nu)
    nu, f_nu = nu[order], f_nu[order]
    grid = np.linspace(nu[0], nu[-1], M)          # step 3
    s = np.interp(grid, nu, f_nu)
    smooth = np.convolve(s, np.ones(SMOOTH) / SMOOTH, mode="same")   # step 4
    r = (s - smooth)[TRIM:M - TRIM]
    g = grid[TRIM:M - TRIM]
    span = (g[-1] - g[0]) * len(r) / (len(r) - 1)  # span of the sampled series (n * dnu)
    I = np.abs(np.fft.rfft(r))                    # step 5, no apodization
    t = np.arange(len(I)) / span
    return t, I, span


def window_snr(wave, flux, ivar, mask, return_arrays=False):
    t, I, span = spectrum_fft(wave, flux, ivar, mask)
    # step 6, amended (AMENDMENTS.md A1): local box of 250 bins centred on the window
    k0 = int(np.searchsorted(t, T_LO))
    box = np.zeros(len(t), bool); box[max(k0 - 125, 0):k0 + 125] = True
    noise = box & ~((t > T_LO - T_EXCL) & (t < T_HI + T_EXCL))
    noise[np.where((t >= T_LO - 0.5 / span) & (t <= T_HI + 0.5 / span))[0]] = False
    sigma = np.sqrt(np.mean(I[noise] ** 2) / 2.0)  # Rayleigh scale
    dt = 1.0 / span                                # step 7, amended (A2): bins within half a bin of the window
    win = np.where((t >= T_LO - dt / 2) & (t <= T_HI + dt / 2))[0]
    k = win[np.argmax(I[win])]
    out = {"snr_window": float(I[k] / sigma), "t_peak": float(t[k]), "sigma": float(sigma),
           "n": int(len(I)), "span": float(span)}
    if return_arrays:
        out.update(t=t, I=I)
    return out


def read_lamost(path):
    with fits.open(path) as h:
        d = h["COADD"].data
        return (np.asarray(d["WAVELENGTH"][0], float), np.asarray(d["FLUX"][0], float),
                np.asarray(d["IVAR"][0], float), np.asarray(d["ANDMASK"][0], int))


def read_sdss(path):
    with fits.open(path) as h:
        d = h["COADD"].data
        return (10 ** np.asarray(d["loglam"], float), np.asarray(d["flux"], float),
                np.asarray(d["ivar"], float), np.asarray(d["and_mask"], int))


def read_any(path):
    with fits.open(path) as h:
        cols = [c.lower() for c in h["COADD"].columns.names]
    return read_sdss(path) if "loglam" in cols else read_lamost(path)


if __name__ == "__main__":
    print("path,snr_window,t_peak,sigma,n,span")
    for p in sys.argv[1:]:
        try:
            o = window_snr(*read_any(p))
            print(f"{p},{o['snr_window']:.4f},{o['t_peak']:.6e},{o['sigma']:.6g},{o['n']},{o['span']:.6e}")
        except Exception as e:
            print(f"{p},ERROR,{e},,,")
