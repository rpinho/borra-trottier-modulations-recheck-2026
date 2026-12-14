# RESULT: no excess at the Borra & Trottier (2016) delay in independent spectra of 105 of their stars (LAMOST, DESI, SDSS repeat epochs), measured with our implementation of their statistic

Lane: LEADS #4. Pre-registration: `FREEZE.md` (commit b2977cb) and `AMENDMENTS.md` (A1, A2 before any target spectrum was
opened; A3 before the off-window and population statistics were computed). **A4 (DESI) and A5 (SDSS repeat epochs) were
added after the LAMOST outcome**, each frozen before any of its own spectra were opened, with a threshold (p < 0.01)
set after the LAMOST outcome. They are not pre-registered in the sense of FREEZE.md. Controls were summarized and
committed (`results/CONTROLS_SUMMARY.md`, commit 540e1ba) before the primary statistic was computed. Revised after two
blind referee rounds (`referee/`). The sensitivity analyses were added at the referee's request, after the outcome.

## What the null is a null of
Every number here uses our implementation of BT16's Fourier statistic. On BT16's own SDSS spectra it does not reproduce
their SNR values: median 3.9 against their 5.2, and 8 of 228 above 5.0 against all of them (frozen control C2: failed).
The cause is unknown and untested.
- The leading candidate is regression to the mean through implementation differences. BT16 selected the tail of
  *their* statistic. Ours is a correlated but different quantity (flux convention, masking, trim, interpolation, noise
  box), so on the same spectra the selected tail regresses on it.
- The rank correlation between our values and BT16's quoted ones (0.18) carries little information, because their
  values are restricted to the range 5.0–6.1.
- The 228 files carry run2d 26 and 104, the reduction families of BT16's DR8 data; we did not check that they are
  byte-identical.
- A post hoc variant closer to a literal reading of BT16 (F_λ, no pixel masking, no trim, σ from the fixed 250-bin box
  that holds the peak, peak included) brings the scale closer: median 4.70, 81 of 228 above 5.0. That variant leaves the LAMOST result unchanged (`results/variant_lit_summary.json`;
  below).

So "no excess" means no excess **in this statistic**, which does pick out the BT16 stars on the spectra they were
selected from (A5 originals, r = 0.86). Amplitude calibrations below are on our SNR scale.

## Answer
In our statistic, the BT16 stars stand out at BT16's delay only in the SDSS exposures they were selected from. In
independent spectra of the same stars there is no population-level excess:

| Independent spectra of BT16 stars | stars | mean rank vs matched controls (frozen statistic) | one-sided p | literal-BT16 variant, mean r (p) [post hoc] | power if every star carries an intrinsic modulation [post hoc] |
|---|---|---|---|---|---|
| LAMOST DR10 LRS (pre-registered primary) | 58 | 0.381 | 0.999 | 0.377 (0.999) | 0.5%: p 6e-5; 0.3%: p 0.45 |
| DESI DR1 (A4, post-outcome) | 26 | 0.473 | 0.68 | | 0.5%: p < 1e-5; 0.3%: p 0.05 |
| SDSS, other epochs of the same stars, same-plate controls (A5, post-outcome) | 52 | 0.549 | 0.13 | 0.576 (0.04) | 0.3%: p 2e-4 |
| *for comparison:* SDSS, the very spectra BT16 selected, same-plate controls | 54 | 0.861 | < 1e-5 | 0.840 (< 1e-5) | |

None of the three samples passes its threshold (LAMOST p < 0.001 frozen; A4/A5 p < 0.01). The A5 point estimates in
both statistics are above 0.5, at 1.2–1.8σ (0.549, 0.576; different-plate repeats 0.574). So the A5 result is "no
significant excess", not "no excess".

**Power when only some stars carry a signal** (post hoc, `results/mixture_power.json`): a random fraction f of the
tested stars gets an intrinsic modulation, and the rest keep their observed values. Power is the chance of reaching the
sample's threshold.

| f | LAMOST 0.5% | LAMOST 1% | A5 0.3% | A5 0.5% | A5 1% |
|---|---|---|---|---|---|
| 0.2 | 0.00 | 0.00 | 0.07 | 0.33 | 0.86 |
| 0.33 | 0.00 | 0.08 | 0.17 | 0.70 | 1.00 |
| 0.5 | 0.01 | 0.84 | 0.29 | 0.94 | 1.00 |
| 1.0 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

So the tests exclude a modulation at ≥ 0.5% intrinsic carried by most of the tested stars, or 1% carried by about a
fifth of them (A5). They do not exclude a weaker signal, or one carried by a minority. The A5 point estimate (0.55–0.58)
is consistent with a persistent subset of roughly 20% at 0.5%.

- Each test is a population rank test, not a per-star detection. Per star, detection at BT16-like amplitudes is only
  about 30–50%, so this does not say that each star individually lacks the peak.
- The star samples overlap; only the noise is independent. 105 distinct stars of the 228 are covered:
  `results/star_coverage.csv` (LAMOST 58, DESI 26, A5 52; LAMOST∩A5 15, DESI∩A5 9, LAMOST∩DESI 12).

For the **58 of BT16's 228 listed stars** that have usable LAMOST DR10 low-resolution spectra, there is no excess
power at BT16's delay (t ≈ 1.6465e-12 s) compared with 50 matched LAMOST stars each. This uses an independent
telescope, spectrograph and pipeline. As pre-registered, the result is conditional on the failed C2.

- **Pre-registered test:** mean rank r = 0.381 over 58 stars; one-sided permutation p = 0.999 (threshold p < 0.001).
  None of the 58 stars is above the detection threshold (SNR > 5.5), and none of their 2,900 control spectra is.
- **Sensitivity (added after the outcome):** a modulation of the star's light with intrinsic amplitude 0.5% of the
  continuum gives p = 6e-5 in this test after blurring by LAMOST's resolution (R = 1800 assumed, Gaussian). At 0.3% it
  gives nothing (p = 0.45). At 1%, p < 1e-5.
- **Is that the right size?** On our SNR scale, calibrated on SDSS spectra (R = 2000), an intrinsic amplitude of
  0.5–0.8% gives window SNR 3.5–5.2. That spans the median we measure for the BT16 stars in SDSS (3.9) and BT16's
  quoted median (5.2).
  - Those SNRs come from the exposures the stars were selected on, so they are inflated by selection, and a real
    persistent amplitude would be smaller.
  - The unbiased estimate is from the repeat exposures (A5): median 2.87 against 2.76 for their controls, an excess at
    or below the 0.3% floor.
  - Our scale also differs from BT16's.
  - BT16's own estimate, "a few times 1e-5 of the total energy", corresponds to A = sqrt(2E). A modulation A cos(...)
    carries a fraction A²/2 of the variance, so E = 2–5e-5 gives A = 0.6–1%.
  - So a signal as strong as the selected SDSS SNR implies, carried by essentially every star, would have been seen in
    LAMOST. Weaker or rarer signals would not (mixture table above).
- Star by star, a star's window SNR in SDSS does not predict its LAMOST window SNR (Spearman ρ = −0.09, 55 stars).
  On its own this does not separate "no modulation" from "a weak one".
- The literal-BT16 variant (post hoc) gives the same LAMOST answer: mean r 0.377, p = 0.999.

## Numbers
| Test (LAMOST, 58 BT16 stars, 50 matched controls each) | mean r | one-sided p | BT16 > 5.5 | controls > 5.5 |
|---|---|---|---|---|
| **Primary** (best-S/N spectrum, full range) | 0.381 | 0.999 | 0/58 | 0/2,900 |
| All spectra per star (85 spectra) | 0.364 | 1.000 | | |
| Blue half (λ < 5700 Å) | 0.355 | 1.000 | 0/58 | 0/2,900 |
| Red half (λ > 5950 Å) | 0.509 | 0.41 | 0/58 | 0/2,900 |
| C4 regridded (log-λ, half-pixel offset) | 0.450 | 0.90 | 0/58 | 0/2,900 |

The Fisher tests of detection fractions (frozen secondary) are uninformative: there are no detections on either side.
The all-spectra null treats repeat spectra of a star as independent, so it is too narrow; only its upper-side p is
quoted. LSF attenuation puts most of a real signal's power in the red half (attenuation about 0.41 at 5500 Å and 0.14
at 3700 Å), which makes the red half (r = 0.509) the more informative one.

Coverage: 65 of the 228 have a LAMOST DR10 LRS spectrum with stellar parameters (98 spectra). Seven have best
S/N(g) < 10 and were dropped as frozen, leaving 58. Not tested: the 170 others, and the 6 stars of BT16's 234 that they
do not list. Controls are matched on LASP Teff, log g, [Fe/H] and S/N(g); mean BT16 − control differences are 0.1 K,
−0.002 dex, −0.003 dex and 0.001 in S/N(g). They are **not** matched on magnitude, plate, fibre or spectrograph.

## Power of the primary test (post-outcome, `results/sens/`)
| Injected into the 58 BT16 LAMOST spectra | mean r | p |
|---|---|---|
| observed-frame 0.1% | 0.44 | 0.95 |
| observed-frame 0.2% | 0.59 | 0.008 |
| observed-frame 0.3% | 0.75 | 1e-5 |
| observed-frame 0.5% | 0.91 | 1e-5 |
| intrinsic 0.5%, R = 1800 | 0.66 | 6e-5 |
| intrinsic 0.75% | 0.82 | 1e-5 |
| intrinsic 1% | 0.90 | 1e-5 |

Per-spectrum detection (SNR > 5.5) on 500 LAMOST control spectra:
- Observed frame (C1, frozen): 0.05, 0.29, 0.75, 0.92, 0.98, 1.00 at A = 0.3, 0.5, 1, 2, 3, 5%; A50 = 0.69%.
- Intrinsic with R = 1800: 0.25, 0.56, 0.73, 0.86, 0.95 at A = 1, 1.5, 2, 3, 5%; A50 ≈ 1.4%.

The rank test across 58 stars is several times more sensitive than per-star detection. Isaacson et al. (2019) put a
limit of about 1% (intrinsic) on three BT16 stars at R = 95,000. Per star, LAMOST is less sensitive than that. As a
population test of the 58 stars it reaches about 0.5% intrinsic.

SDSS calibration of the amplitude, from intrinsic injections at R = 2000 into 120 SDSS spectra of control stars:

| intrinsic A | median window SNR |
|---|---|
| 0.5% | 3.5 |
| 1% | 6.4 |
| 1.5% | 9.3 |
| 2% | 12.3 |

## Controls
- **C1 injection:** above. The injected signal is a single cosine with one phase and the same intrinsic amplitude at
  every wavelength. A real signal with wavelength-dependent amplitude or phase would be detected differently.
- **C2 reproduction on SDSS DR17 (FAILED as frozen):** BT16 stars' own SDSS spectra (227 analysed) give median window
  SNR 3.90 in our pipeline; only 8 of 228 (3.5%) are above 5.0. BT16 quote 5.0–6.1 for all of them, and our values
  correlate only weakly with theirs (Spearman 0.18, on BT16 values restricted to 5.0–6.1). The frozen pass criterion (> 50% above 5.0) fails.
  - The gap is not the noise estimator. BT16's fixed-box estimator, with the peak inside the box, gives a median of 3.30
    (r = 0.985 to ours) and puts none above 5.0. This was checked by the referee and by us.
  - The cause is unknown; see "What the null is a null of" (leading untested candidate: the tail selected on BT16's
    statistic regresses on ours).
  - The BT16 stars do stand far above SDSS spectra of control stars (median 2.49; Mann-Whitney p = 9e-29). These are
    the same spectra the stars were selected from, so that is expected from the selection itself and says nothing
    about a real signal.
  - Note that A1 (a local noise box, adopted on white-noise grounds before any target was opened) came after the C2
    criterion was written. It is not, however, the cause of the scale gap (above).
- **C3 noise null** (3,245 control spectra replaced by Gaussian noise with their own ivar): 0 above 5.5 (expected
  ~0.003), 4 above 4 (expected ~2–3). The statistic is calibrated.
- **C4 resampled grid:** no excess. C4 was not run with an injected signal, so it shows only that the null holds on a
  different grid, not that a signal would survive regridding.
- **Two implementations** (A, and B written blind from FREEZE.md): agree on 200 population spectra to 1.1% median
  (max 2.9%); the same peak bin in 200 of 200.

## Independent epochs and a third instrument (A4, A5; frozen after the LAMOST outcome, before their own data)
**SDSS repeat epochs (A5).** The crossmatch found 90 further SDSS DR17 spectra of 57 BT16 stars. Of these, 87 spectra of
55 stars passed class STAR and zwarning = 0. Five stars were not tested:
- 3000-54892-0071 and 3334-54927-0210: zwarning ≠ 0.
- 3112-54802-0569 and 3180-54864-0564: fewer than 5 controls (3 and 2).
- 3000-54843-0037: its repeat failed the good-pixel check.

That leaves 52 stars (53 in the paired test, which needs no controls). Two filters not stated in A5 were applied
identically to every spectrum: the control may not be the target's own fibre, and no control may lie within 3″ of any
BT16 star. Each spectrum, BT16's original included, is compared with up to 10 stars on the same plate and night
(same subclass, S/N within 0.67–1.5×) (`scripts/sdss_repeats.py`, `results/a5_summary.json`).
- BT16's original spectra vs same-plate controls: mean r 0.861 (p < 1e-5); median window SNR 4.04 vs 2.87. This is the
  selection: the stars were chosen on these exposures.
- The same stars in other exposures: mean r 0.549 (one-sided p = 0.13; 41 different-plate repeats 0.574, 12 same-plate
  repeats 0.480); median SNR 2.87 vs 2.76; none above 5.
- Paired, the same star from original to repeat: median SNR 3.99 → 2.87 (Wilcoxon p = 1e-7); Spearman between the two
  epochs −0.10.
- Power: an intrinsic modulation injected into the repeat spectra (R = 2000) gives mean r 0.66 (p = 2e-4) at 0.3% and
  0.78 (p < 1e-5) at 0.5% (`results/a5_power.json`).
- With the literal-BT16 variant (post hoc): originals r 0.840, repeats r 0.576 (p = 0.04, above the 0.01 threshold).
- Reading: the excess seen in BT16's own exposures is not found again when the same stars are observed with the same
  instrument on other plates or nights. This points to an
  exposure-dependent effect. It has **not** been shown to be photon noise: it could be noise, an instrumental or
  reduction systematic that changes between plates and nights (sky subtraction, telluric or flux-calibration
  residuals, fibre behaviour), or a signal that varies in time.
  - The point estimates are above 0.5: frozen 0.549, literal variant 0.576 (p = 0.04), different-plate repeats 0.574
    (p = 0.07, 41 stars). None is significant at the frozen 0.01, and a persistent subset of ~20% at ~0.5% is not
    excluded (mixture table).
  - Our statistic has little test–retest reliability: epoch-to-epoch Spearman ρ is about −0.2 to 0 for LAMOST and SDSS
    repeats of BT16 stars. Under tail selection, the original-vs-repeat correlation (−0.10) is range-restricted and
    says little.
  - 5 of the 87 repeats are BOSS spectra (run2d v5_13_2), a different reduction from the originals (26, 104). Each
    has controls from its own plate.

**DESI DR1 (A4).** 27 BT16 stars have DESI spectra (fetched via NOIRLab SPARCL). Each is compared with the 20 DESI stars
of the same redrock subtype and program within 5°, |ΔRV| < 150 km/s, nearest in S/N (one star had only 9 and was
dropped). Mean r 0.473 (p = 0.68), median SNR 2.56 vs 2.62, no star above 5.5. With intrinsic 0.5% injected, p < 1e-5
(`results/a4_desi_summary.json`). DESI is consistent with both no deficit and the LAMOST deficit (SE 0.057).

**Not usable:** LAMOST MRS (5–6 BT16 stars, only 400 Å blue arm), Gaia DR3 RVS (at most 6), APOGEE (infrared), GALAH,
RAVE, Gaia-ESO (none). Counts in `_work/OTHER_SPECTRA_NOTES.md`. HIP 62207, sometimes cited as a BT16 star, is not in
BT16's tables and is not used.

## The baseline the controls must beat
Hippke (2019) showed that peaks at this delay arise from the spacing of ordinary absorption lines. Every comparison here
is therefore against stars of the same type observed the same way, which share that line structure, rather than against
a noise expectation. C5 shows the line-spacing baseline directly: ordinary F–K stars have more power at the window than
at nearby delays, and A stars do not. Line structure alone gives F2–K1 stars a tail above SNR 4 about 33 times the
off-window rate, so a heavy tail in a large search is expected without any systematic or signal.

## C5: population and off-window delays
24,000 LAMOST DR10 spectra (`results/c5_population.csv`): 20,000 F2–K1 dwarfs with log g > 4 and S/N(g) > 30, plus 2,000
A and 2,000 K5–K7 dwarfs. Each was scored at the BT16 window and at 20 off-window delays of the same width (A3).

| Group | window SNR > 5.5 | window mean SNR | off-window mean SNR (range over 20 delays) | window > 4 | off-window > 4 |
|---|---|---|---|---|---|
| F2–K1 | 0 / 20,000 | 2.49 | 1.51 (0.98–2.22) | 0.36% | 0.011% |
| A | 0 / 2,000 | 1.81 | 1.57 (1.32–1.85) | 0.05% | 0.04% |
| K5–K7 | 0 / 2,000 | 2.34 | 1.44 (0.82–2.60) | 0% | 0% |

- None of the 24,000 spectra is above BT16's threshold at the window. BT16 report about 1% of F2–K1 stars above it in
  SDSS. Rough expectation if 1% of F2–K1 dwarfs carried a modulation at the observed-frame A50: about 100 detections
  here. That figure assumes the S/N ≥ 10 control A50 and no LSF loss; with LSF loss at the SDSS-calibrated amplitudes it
  would be lower, but well above 0.
- The window is not neutral for ordinary stars in LAMOST:
  - In F2–K1 dwarfs it has the highest mean SNR of all 21 delays, and its tail above 4 is about 33 times the
    off-window rate.
  - In A stars, which have few metal lines, the window differs little from other delays.
  - This is consistent with power from the spacing of ordinary absorption lines (Hippke 2019) near this delay. It does
    not establish it: we ran no synthetic line-list control, and a shared sampling structure could also contribute.
- On the BT16 stars and their controls (`results/offwin_*`): control medians are 2.11 at the window and 1.26–1.84 away
  from it. The BT16 stars do not exceed their controls at any of the 21 delays.
- A3 note: the window SNR (not the off-window delays) of 200 population spectra had already been seen in the A/B
  cross-check before A3 was written.

## An unexpected deficit (post hoc, not pre-registered)
The BT16 stars sit slightly *below* their controls at the window in LAMOST.

What we see:
- Mean r is 0.381. The two-sided p ≈ 0.002 from the frozen permutation null (z ≈ −3.1). 15 of 58 stars have r < 0.1,
  against ~6 expected.
- It is specific to the window: at the 20 off-window delays, mean r runs from 0.44 to 0.57. If the window had been
  picked as the most extreme of the 21 delays, the p would be about 0.04.
- It comes from the blue half (0.355; red 0.509) and shrinks on the regridded spectra (0.450). The regridded spectra are
  also more coarsely sampled, so the shrinkage does not isolate a cause.
- It persists in the 27 non-best spectra of the same stars (the referee measured mean r 0.40, SE 0.06). These share
  the same controls.
- According to the referee, it is in the peak amplitude (r 0.43), not the local noise (0.50).

What it is not:
- A mismatch in Teff, log g, [Fe/H] or S/N(g).
- Radial velocity: the |RV| distributions agree (KS p = 0.50), and control window SNR does not trend with RV (ρ = 0.03).
- Galactic latitude: there is no trend, and restricting controls to |b| > 30° gives 0.377.

Untested candidates: quantities we did not match (magnitude, plate, spectrograph; control window SNR varies 1.84–2.19
across LAMOST's 16 spectrographs), and stellar properties that change line power at this delay at fixed LASP
parameters (rotation, binarity, α enhancement). One could also be a selection effect: stars picked in SDSS for a high
peak over a low local noise may have weaker line structure at this delay. The deficit points the opposite way from
what a real modulation would produce, and it was not predicted. We report it as an open oddity and draw no conclusion
from it.
The deficit lowers the baseline of the LAMOST power tests by about 0.12 in mean r, because injected signals are added
to the observed values. If the deficit belongs to the control set (the referee's reading, given the statistic's low
test–retest reliability), the LAMOST sensitivity is better than quoted. If it belongs to the stars, the quoted
sensitivity stands. We cannot tell which.

## What this does and does not show
- It shows that for 58 of BT16's 228 stars, an independent instrument sees no excess at BT16's delay in our statistic.
  The population test there detects an intrinsic modulation of 0.5% carried by every star, or 1% carried by half of
  them.
- With A4 and A5, 105 distinct BT16 stars have at least one independent spectrum. None of the three samples shows a
  significant population-level excess (A5's point estimate is 0.55–0.58). Per-star detection was not the test.
- The LAMOST test alone does not test the other 170 listed stars or BT16's exact statistic, which our pipeline does not reproduce on SDSS
  (C2). It also does not cover modulations below ~0.5% intrinsic, signals that vary in time, or signals whose amplitude
  or phase changes strongly with wavelength.
- It does not say what produced BT16's peaks.

## Files
- Pipeline: `scripts/bt_fft.py` (implementation A), `scripts/bt_fft_b.py` (implementation B), `scripts/run_snr.py`
  (modes orig, regrid, noise, inject, inject_lsf).
- Statistics: `scripts/primary.py`, `scripts/c5_population.py`, `scripts/header_meta.py` (post hoc); A4 `scripts/desi_fetch.py`, `scripts/desi_run.py`;
  A5 `scripts/sdss_repeats.py`, `scripts/a5_power.py`.
- Results are in `results/`, with the post-outcome sensitivity runs in `results/sens/`.
- Data provenance and sha256: `data/fetch_manifest.csv`. LAMOST DR10 v2.0 and SDSS DR17 are public.
