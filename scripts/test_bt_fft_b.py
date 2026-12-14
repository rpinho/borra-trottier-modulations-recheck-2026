#!/usr/bin/env python
"""Self-test for bt_fft_b.py (blind implementation B)."""
import glob
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bt_fft_b as B  # noqa: E402

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rng = np.random.default_rng(20261213)


def uniform_nu_wave(lam_lo=3700.0, lam_hi=9100.0, n=B.M):
    """Wavelengths whose frequencies are exactly the M-point grid (interp is identity)."""
    nu = np.linspace(B.C_ANG_PER_S / lam_hi, B.C_ANG_PER_S / lam_lo, n)
    return (B.C_ANG_PER_S / nu)[::-1]


def noise_bins(res):
    return B.noise_box(res["t"])


def test_a(n_real=1000):
    """White noise in F_nu: I/sigma over the local A1 noise box ~ Rayleigh(1).

    Run on the uniform-nu grid (interpolation is the identity) and on the native LAMOST and
    SDSS log-lambda grids (interpolation colours the noise; the local box absorbs that).
    sigma is fitted from the same bins, so per-realization KS p-values are conservative
    (Lilliefors effect); pass = pooled KS p > 0.01 and <= 2% of realizations at p < 0.01.
    Also checks the exceedance rate of I/sigma > 4 against exp(-8) = 3.35e-4.
    """
    ok = True
    for name, wave in [("uniform-nu grid", uniform_nu_wave()),
                       ("LAMOST log grid", 10 ** (3.5682 + 1e-4 * np.arange(3909))),
                       ("SDSS log grid", 10 ** (3.5788 + 1e-4 * np.arange(3837)))]:
        ivar, mask = np.ones_like(wave), np.zeros_like(wave)
        pooled, pvals, snrs = [], [], []
        for _ in range(n_real):
            fnu = 1.0 + 0.01 * rng.standard_normal(wave.size)
            res = B.window_snr(wave, fnu / wave ** 2, ivar, mask, return_arrays=True)
            x = res["I"][noise_bins(res)] / res["sigma"]
            pooled.append(x)
            pvals.append(stats.kstest(x, stats.rayleigh(scale=1).cdf).pvalue)
            snrs.append(res["snr_window"])
        pooled, pvals, snrs = np.concatenate(pooled), np.array(pvals), np.array(snrs)
        p_pool = stats.kstest(pooled, stats.rayleigh(scale=1).cdf).pvalue
        frac = np.mean(pvals < 0.01)
        good = p_pool > 0.01 and frac <= 0.02
        ok &= good
        print(f"(a) {name:16s} {n_real} realiz., {pooled.size} bins: pooled KS p = {p_pool:.3g}, "
              f"mean I/sigma {pooled.mean():.4f} (1.2533), frac(I/sigma>4) {np.mean(pooled > 4):.2e} "
              f"(3.35e-04), single-realiz. p<0.01: {frac:.3f}; window SNR median {np.median(snrs):.2f} "
              f"max {snrs.max():.2f} -> {'PASS' if good else 'FAIL'}")
    return ok


def test_b():
    """Flat spectrum x (1 + 0.02 cos(2 pi nu t0)): large SNR, t_peak within 1 bin of t0."""
    t0 = 1.6465e-12
    ok = True
    for name, wave in [("uniform-nu grid", uniform_nu_wave()),
                       ("LAMOST log grid", 10 ** (3.5682 + 1e-4 * np.arange(3909))),
                       ("SDSS log grid", 10 ** (3.5788 + 1e-4 * np.arange(3837)))]:
        nu = B.C_ANG_PER_S / wave
        fnu = 1.0 + 0.02 * np.cos(2 * np.pi * nu * t0)
        fnu_noisy = fnu + 0.002 * rng.standard_normal(wave.size)
        for lab, f in [("noiseless", fnu), ("noise 0.2%", fnu_noisy)]:
            res = B.window_snr(wave, f / wave ** 2, np.ones_like(wave), np.zeros_like(wave))
            dt = 1.0 / res["dnu_span"]
            nbin = abs(res["t_peak"] - t0) / dt
            good = res["snr_window"] > 5.5 and nbin <= 1.0
            ok &= good
            print(f"(b) {name:16s} {lab:10s}: SNR = {res['snr_window']:10.1f}, t_peak = "
                  f"{res['t_peak']:.5e} s ({nbin:.2f} bins from t0, bin = {dt:.3e} s), "
                  f"window bins {res['window_bins']} -> {'PASS' if good else 'FAIL'}")
    return ok


def test_c():
    files = sorted(glob.glob(os.path.join(LANE, "data/raw/access_test/lamost_spec/*.fits.gz")))
    files.append(os.path.join(LANE, "data/raw/access_test/sdss_spec/spec-1034-52525-0369.fits"))
    print("(c) sample spectra")
    print("    file,snr_window,t_peak,sigma,n_samples,dnu_span,window_bins,n_noise_bins")
    for p in files:
        res = B.window_snr(*B.read_any(p))
        print(f"    {os.path.basename(p)},{res['snr_window']:.4f},{res['t_peak']:.5e},"
              f"{res['sigma']:.5g},{res['n_samples']},{res['dnu_span']:.5e},"
              f"{res['window_bins']},{res['n_noise_bins']}")
    return True


if __name__ == "__main__":
    a = test_a()
    b = test_b()
    test_c()
    print("ALL PASS" if (a and b) else "SOME FAIL")
    sys.exit(0 if (a and b) else 1)
