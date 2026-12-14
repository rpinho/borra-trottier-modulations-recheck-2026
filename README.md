# Do Borra & Trottier's periodic spectral modulations show up again in independent spectra?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25212044.svg)](https://doi.org/10.5281/zenodo.25212044)

The question: Borra & Trottier (2016, PASP 128, 114201) found a Fourier peak at a delay of about 1.6465e-12 s in the
SDSS spectra of 234 F–K stars, out of 2.5 million, and listed ETI as one possible explanation. Do the same stars show
the peak in other spectra of them: LAMOST DR10, DESI DR1, and other SDSS exposures?

We took the 228 stars listed in their Tables 1–2 and compared each one with matched stars of the same type observed
the same way. Comparing like with like matters because ordinary absorption-line spacing also puts power at this delay
(Hippke 2019). `FREEZE.md` fixed the statistic, the threshold and the controls before any spectrum of a listed star was
opened. Changes are in `AMENDMENTS.md`: A1–A3 came before the outputs they affect; A4 (DESI) and A5 (SDSS repeat
epochs) came after the LAMOST result, each before its own spectra were opened.

## What we found

**No significant excess at their delay in independent spectra of 105 of the 228 stars.**

| Spectra of the listed stars | stars | mean rank vs matched controls | one-sided p |
|---|---|---|---|
| LAMOST DR10 low-resolution (pre-registered test) | 58 | 0.381 | 0.999 |
| DESI DR1 (A4) | 26 | 0.473 | 0.68 |
| SDSS, other exposures of the same stars, controls from the same plate and night (A5) | 52 | 0.549 | 0.13 |
| SDSS, the exposures they were selected from (for comparison) | 54 | 0.861 | < 1e-5 |

- In our statistic the stars stand out only in the exposures they were selected on. Observed again with the same
  instrument, their median window SNR drops from 3.99 to 2.87, close to the control median of 2.76.
- This points to an effect that depends on the exposure. It is not shown to be photon noise: an instrumental or
  reduction effect, or a signal that varies in time, would look the same.
- The power of the test depends on how many stars carry a signal.
  - An intrinsic modulation of 0.5% of the continuum, carried by every star, is found in LAMOST at p = 6e-5.
  - In the repeat exposures, 1% carried by a fifth of the stars is found 86% of the time.
  - A weaker signal, or one carried by a minority of the stars, is not excluded. The repeat-exposure estimates (0.55–0.58)
    leave room for a persistent subset of about 20% at about 0.5%.
- In 24,000 ordinary LAMOST F–K and A dwarfs, none passes their threshold at this delay. F–K stars have more power at
  this delay than at nearby ones and A stars don't, which is consistent with line spacing.

## What this is and isn't

- Every number uses our implementation of their statistic. On their own SDSS spectra it does not reproduce their SNR
  values: median 3.9 against their 5.2 (the frozen control C2 failed). We don't know why. A variant closer to a literal
  reading of their method gets nearer (median 4.7) and gives the same LAMOST answer. So this is a null for this
  statistic, not for theirs.
- The tests are population tests, not per-star detections.
- 123 of the 228 listed stars have no usable independent spectrum here, and the 6 unlisted stars of the 234 can't be
  tested.
- There is an unexplained, post hoc deficit in LAMOST: the listed stars sit slightly below their controls at this delay
  (two-sided p ≈ 0.002). It goes the opposite way from a signal, and DESI doesn't settle it.
- It says nothing about what made the original peaks.
- It is not peer-reviewed. A blind AI referee (Claude, clean room) checked it in three rounds: REVISE, REVISE, then
  MINOR REVISION, with no fatal issues. Its reports and our responses are in `referee/`.

Details, all numbers and the controls are in `RESULT.md`.

## Reproduce

Python 3.12 with numpy, scipy, pandas, astropy, requests and sparclclient. The spectra are public and are not included.
`scripts/fetch_*.py`, `scripts/desi_fetch.py` and `scripts/sdss_repeats.py fetch` download them into `data/raw/` from
LAMOST DR10 v2.0, SDSS DR17 and NOIRLab SPARCL. `data/fetch_manifest.csv` has the sha256 of every LAMOST and SDSS file
used. Then `scripts/run_snr.py` and `scripts/primary.py` (LAMOST), `scripts/desi_run.py` (A4),
`scripts/sdss_repeats.py run` (A5) and `scripts/c5_population.py` (population) write the tables in `results/`.

## Files

`FREEZE.md`, `AMENDMENTS.md`, `RESULT.md`, `PRIOR_ART.md` (the papers read before freezing), `scripts/` (two
independent implementations of the statistic, `bt_fft.py` and `bt_fft_b.py`, plus the tests), `results/`, `data/`
(star lists, matched controls, cross-matches), `referee/`.

## Credits

AI agents (Claude) did the analysis; I directed it. Data: LAMOST DR10 (Guoshoujing Telescope), SDSS DR17, DESI DR1 via
NOIRLab's SPARCL. Prior work: Borra & Trottier 2016; Borra 2012, 2013; Isaacson et al. 2019; Hippke 2019.
