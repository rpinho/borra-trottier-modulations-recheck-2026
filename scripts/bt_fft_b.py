#!/usr/bin/env python
"""Independent (blind) implementation "B" of the FREEZE.md "Pipeline" recipe.

Written only from FREEZE.md (section "Pipeline"), _work/DATA_ACCESS_NOTES.md and the
file layout of the access_test sample FITS. scripts/bt_fft.py was NOT read.

Ambiguity choices (most literal reading of FREEZE.md in each case)
------------------------------------------------------------------
A1  Vacuum: both readers trust the primary-header keyword VACUUM = T (present in all
    sample LAMOST and SDSS files). No air->vacuum conversion. LAMOST uses the stored
    WAVELENGTH column; SDSS uses 10**loglam (DR8+ loglam is vacuum, header confirms).
    The readers raise if VACUUM is present and not True.
A2  Bad pixel = ivar <= 0 OR and-mask != 0 OR non-finite flux/ivar. Rejected pixels are
    replaced by linear interpolation in wavelength between the nearest good pixels;
    rejected pixels at either end of the spectrum take the value of the nearest good
    pixel (np.interp constant extrapolation). The frequency range is the full stored
    wavelength range, not only the good-pixel range ("the spectrum's own [nu_min, nu_max]").
A3  F_nu = F_lambda * lambda**2 (lambda in Angstrom; constant factors irrelevant).
    The F_lambda -> F_nu conversion is done on the native pixels, then F_nu is linearly
    interpolated (in nu) onto the M = 3900 grid, endpoints included (np.linspace).
A4  Moving average: centred boxcar of exactly 97 samples (= round(0.025*3900)); the
    average is subtracted; then 49 samples are dropped at each end, leaving 3802 samples,
    all of which have a complete 97-sample window.
A5  FFT: one-sided np.fft.rfft of the 3802 trimmed samples, no apodization, no zero
    padding, no mean removal beyond step 4. I_k = |rfft|, k = 0..N//2.
A6  [AMENDMENTS A2] Delays are the standard DFT ones: t_k = k / (n*d_nu), n = 3802
    trimmed samples, d_nu = grid spacing; "dnu_span" in the output is n*d_nu.
    (Superseded: the original literal reading used (n-1)*d_nu.)
A7  Step 6 follows AMENDMENTS.md A1 (local box), which replaces the FREEZE global
    [t(N=250), t_max] range: k0 = first bin with t_k >= 1.6453e-12 s; the box is bins
    k0-125 .. k0+124 inclusive (250 bins; k0 itself is the 126th). If the box runs
    past either end of the rfft output it is clipped (does not happen for LAMOST/SDSS,
    k0 ~ 740-772 of ~1901).
A8  Noise exclusion "within +-0.03e-12 s of the window": bins in the box with
    1.6453e-12 - 0.03e-12 <= t_k <= 1.6474e-12 + 0.03e-12 are dropped, and (A2) the
    window bins are dropped too (already inside that range; ~29 dropped, ~221 remain). sigma = sqrt(mean(I_k**2)/2) over the remaining bins.
A9  [AMENDMENTS A2] Window: every bin with 1.6453e-12 - dt/2 <= t_k <= 1.6474e-12 + dt/2
    (inclusive), dt = 1/(n*d_nu); normally 2-3 bins. Window SNR = max I/sigma over them.
    The A1 box centre k0 stays "first bin with t_k >= 1.6453e-12" (A1 unchanged).
A10 Absolute flux scale is irrelevant (SNR is scale-free), so LAMOST relative and SDSS
    absolute fluxes are used as stored.
"""
import sys

import numpy as np

C_ANG_PER_S = 2.99792458e18  # speed of light in Angstrom/s

M = 3900
MA_LEN = 97          # 2.5% of M, B13
TRIM = 49            # samples dropped at each end after the moving average
BOX = 250            # local noise box (AMENDMENTS A1)
WIN_LO, WIN_HI = 1.6453e-12, 1.6474e-12
EXCL = 0.03e-12


def _check_vacuum(header, path):
    if "VACUUM" in header and not bool(header["VACUUM"]):
        raise ValueError(f"{path}: VACUUM keyword is False; air wavelengths not handled")


def read_lamost(path):
    """LAMOST LRS COADD -> (wave_vac [A], flux, ivar, mask) with mask = ANDMASK."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        _check_vacuum(h[0].header, path)
        d = h["COADD"].data
        wave = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
        flux = np.asarray(d["FLUX"][0], dtype=np.float64)
        ivar = np.asarray(d["IVAR"][0], dtype=np.float64)
        mask = np.asarray(d["ANDMASK"][0], dtype=np.float64)
    return wave, flux, ivar, mask


def read_sdss(path):
    """SDSS spec-*.fits COADD -> (wave_vac [A], flux, ivar, mask) with mask = and_mask."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        _check_vacuum(h[0].header, path)
        d = h["COADD"].data
        wave = 10.0 ** np.asarray(d["loglam"], dtype=np.float64)
        flux = np.asarray(d["flux"], dtype=np.float64)
        ivar = np.asarray(d["ivar"], dtype=np.float64)
        mask = np.asarray(d["and_mask"], dtype=np.int64)
    return wave, flux, ivar, mask


def read_any(path):
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        cols = [c.lower() for c in h["COADD"].columns.names]
    return read_lamost(path) if "wavelength" in cols else read_sdss(path)


def window_bins(t):
    """Indices of the A2 window: t_k in [WIN_LO - dt/2, WIN_HI + dt/2], dt = t[1]."""
    dt = t[1] - t[0]
    return np.where((t >= WIN_LO - dt / 2) & (t <= WIN_HI + dt / 2))[0]


def noise_box(t):
    """Boolean selection of the noise bins of AMENDMENTS A1/A2 for delay array t."""
    k0 = int(np.argmax(t >= WIN_LO))
    lo, hi = max(k0 - BOX // 2, 0), min(k0 + BOX // 2 - 1, t.size - 1)
    k = np.arange(t.size)
    sel = (k >= lo) & (k <= hi) & ~((t >= WIN_LO - EXCL) & (t <= WIN_HI + EXCL))
    sel[window_bins(t)] = False
    return sel


def window_snr(wave_vac_angstrom, flux, ivar, mask, return_arrays=False):
    wave = np.asarray(wave_vac_angstrom, dtype=np.float64)
    flux = np.asarray(flux, dtype=np.float64)
    ivar = np.asarray(ivar, dtype=np.float64)
    mask = np.asarray(mask)
    order = np.argsort(wave)
    wave, flux, ivar, mask = wave[order], flux[order], ivar[order], mask[order]

    # 1. mask and interpolate across rejected pixels
    good = (ivar > 0) & (mask == 0) & np.isfinite(flux) & np.isfinite(ivar)
    if good.sum() < 2:
        raise ValueError("fewer than 2 good pixels")
    f_lam = np.interp(wave, wave[good], flux[good])

    # 2. F_nu ∝ F_lambda lambda^2 ; nu = c/lambda
    f_nu = f_lam * wave ** 2
    nu = C_ANG_PER_S / wave
    nu_r, fnu_r = nu[::-1], f_nu[::-1]  # increasing nu

    # 3. M equally spaced frequencies over the spectrum's own range
    nu_grid = np.linspace(nu_r[0], nu_r[-1], M)
    y = np.interp(nu_grid, nu_r, fnu_r)

    # 4. centred moving average of 97 samples, subtract, trim 49 per side
    ma = np.convolve(y, np.ones(MA_LEN) / MA_LEN, mode="same")
    r = (y - ma)[TRIM:M - TRIM]
    nu_t = nu_grid[TRIM:M - TRIM]
    n = r.size

    # 5. FFT modulus, delays
    I = np.abs(np.fft.rfft(r))
    dnu = (nu_t[-1] - nu_t[0]) / (n - 1)
    span = n * dnu  # A2: standard DFT delays
    k = np.arange(I.size)
    t = k / span

    # 6. Rayleigh sigma, local 250-bin box centred on the window (AMENDMENTS A1)
    sel = noise_box(t)
    sigma = float(np.sqrt(np.mean(I[sel] ** 2) / 2.0))

    # 7. window (AMENDMENTS A2)
    win = window_bins(t)
    j = win[np.argmax(I[win])]
    out = dict(snr_window=float(I[j] / sigma), t_peak=float(t[j]), sigma=sigma,
               n_samples=int(n), dnu_span=float(span), n_noise_bins=int(sel.sum()),
               window_bins=win.tolist())
    if return_arrays:
        out["t"] = t
        out["I"] = I
    return out


def main(argv):
    if not argv:
        print("usage: bt_fft_b.py FILE [FILE...]", file=sys.stderr)
        return 2
    print("path,snr_window,t_peak,sigma")
    for p in argv:
        try:
            res = window_snr(*read_any(p))
            print(f"{p},{res['snr_window']:.6g},{res['t_peak']:.6e},{res['sigma']:.6g}")
        except Exception as e:  # keep going over a batch
            print(f"{p},nan,nan,nan  # ERROR {type(e).__name__}: {e}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
