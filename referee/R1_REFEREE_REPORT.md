# Referee report (blind, R1): BT16 stars in LAMOST DR10

Scope. I read FREEZE.md, AMENDMENTS.md, RESULT.md, CONTROLS_SUMMARY.md, scripts/ and results/. I re-ran the code on the
data in the repo, using a venv outside the repo and scratch scripts in `../work/`. Git history was not available.

**Re-checked and found correct**
- Primary rank test: mean r = 0.381 on 58 stars. A 200,000-draw permutation gives upper p = 0.999 and lower p = 0.0010
  (two-sided about 0.002). The null SD is 0.039, so the deficit is z = -3.1.
- C1 injection: I re-ran 300 of the control spectra. Detection is 0.30 at A = 0.5% and 0.76 at A = 1%, which matches
  the repo. A50 = 0.69% follows from the log-linear interpolation.
- Power check: re-injecting at A = 0.5% and 1% into the BT16 spectra gives p < 1e-4.
- Windows and noise: the DFT delays t_k = k/(n·δν) in `bt_fft.py:41-44` are correct. The window bin rule (A2) and the
  local Rayleigh σ (`bt_fft.py:49-57`) are implemented as described. C3 shows the statistic is calibrated on
  white noise.
- Population table: C5 values reproduce from `c5_population.csv`.

**Could not check**
- The 24,000 population spectra themselves; C5 was checked from the table only.
- Implementation B (`bt_fft_b.py`) as an independent implementation; I read only its agreement table.
- That the amendment dates are true; there is no git history.
- Whether LAMOST DR10's actual R and LSF match what I assumed in the attenuation test below (R = 1800, Gaussian).

---

## 1. Pre-registration honesty

**No FATAL problems found.** A1 and A2 are plausible pre-outcome changes: they were motivated by white noise and by
non-target spectra, and they are applied identically to every star. A3 only fixes unspecified details.

- **MINOR** `AMENDMENTS.md:22-23`. A3 says it was written before any C5 statistic was computed. But A2's cross-check
  (`:14`) already scored the window on 200 population spectra, so the window SNR of a few C5 spectra was seen before the
  off-window delays were fixed. The risk is negligible, but say so.
- **MINOR** `AMENDMENTS.md:7`. A1 (a local noise box) is the likely reason the frozen C2 criterion fails: our SNR scale
  is about 0.75× BT16's. It was chosen on white-noise grounds before any target was opened, so it is honest. RESULT.md
  should still say outright that the frozen C2 pass criterion was fixed with the global σ in mind, and that A1 changed
  the scale before C2 was run.
- **MINOR** `FREEZE.md:74` and `RESULT.md:90`. C4 was never run with an injected signal. As a control it therefore
  shows only that the primary result changes on a different grid, not that an injected signal survives it.

## 2. Pipeline fidelity

The pipeline is a fair implementation of BT16's method. Its main deviations are:
- a local 250-bin noise box with the window excluded, instead of BT16's 8 fixed boxes where the window sits inside the
  noise box;
- masking of bad pixels, which BT16 do not describe;
- a 49-sample trim.

None of these is wrong. The delay scale is physical and independent of spectrum length, and the window covers 2–3 bins.

- **MAJOR** `RESULT.md:42-44` and `CONTROLS_SUMMARY.md:26-28` attribute the C2 SNR shortfall (ours 3.9, BT16 5.19) to
  "likely the noise estimate (BT16: 8 boxes of 250...)". **I tested this and it is wrong.** I computed BT16's estimator
  directly on the 227 SDSS spectra: σ² = ΣI²/(2·250) in the fixed 250-bin box containing the window, which includes the
  peak. The median SNR is 3.31, lower than ours (3.90), and the Spearman correlation with our SNR is 0.98. None
  of the spectra exceeds 5.0 with BT16's estimator (ours: 8 of 228). The estimator therefore does not explain the shortfall.
  - More likely causes are winner's curse and reduction differences. BT16 listed the extreme tail of about 2.5 million
    spectra with SNR of at least 5.0–5.5, so re-measuring them in DR17, a different reduction and flux calibration from
    BT16's DR8, regresses to the mean. BT16's quoted SNR is also truncated at the selection threshold.
  - Our SNRs are also uncorrelated with BT16's: Spearman 0.18.
  - Remove or correct the sentence. Disclose that the scale mismatch is unexplained and that the frozen C2 criterion
    failed.
- **MAJOR** `RESULT.md:15-16`. "The BT16 selection does carry over in their own SDSS spectra ... p = 9e-29" is
  circular. The SDSS spectra are the same photons the stars were selected on, so an elevated statistic is guaranteed by
  selection. It is not a replication, and it does not show that the pipeline is sensitive to the BT16 effect. The
  headline paragraph presents C2 as a success while the frozen criterion failed (`CONTROLS_SUMMARY.md:26-28`). Say that
  C2 failed, and move the SDSS result out of the headline.

## 3. Controls and sensitivity

- **MAJOR (sensitivity overstated and mis-compared)** `RESULT.md:36-38` and `:84-85`. C1 multiplies already-observed
  LAMOST spectra by 1 + A·cos, so A is the amplitude after the instrument. A real modulation in stellar light is
  attenuated by the LSF by exp(-2π²σ_ν²t²), and the authors' own notes (`PRIOR_ART_NOTES.md` §4) put this at about 0.41
  at 5500 Å and 0.14 at 3700 Å for R = 1800. I repeated C1 with an amplitude A(λ) = A_int·exp(-2π²σ_ν²t²), R = 1800,
  on 300 controls:

  | Intrinsic A | detected, no LSF | detected, with LSF |
  |---|---|---|
  | 1% | 0.76 | 0.26 |
  | 2% | 0.93 | 0.74 |
  | 3% | 0.98 | 0.89 |

  The intrinsic A50 is therefore about 1.5%, not 0.69%.
  - The comparison to Isaacson et al. ("about 1% at R = 95,000") is apples to oranges: LAMOST is about 1.5× less
    sensitive than that limit, not 1.4× more.
  - "The test had the power to see a signal of that size" is true only for a modulation that survives the LSF
    unattenuated.
  - Report both the observed-frame and intrinsic A50, and state the assumed R.
  - By the same attenuation, the signal sits mostly in the red. The red half (r = 0.509) is the half that matters, and
    the blue half should carry almost no information.
- **MAJOR (A50 is the wrong summary for the stated test)** The primary test is a rank test over all 58 stars, much more
  sensitive than per-star detection at 5.5σ. Injecting a constant A into the 58 BT16 spectra (post-LSF, my run) gives:

  | A | mean r | p |
  |---|---|---|
  | 0.1% | 0.43 | 0.96 |
  | 0.2% | 0.60 | 0.007 |
  | 0.3% | 0.82 | 5e-5 |
  | 0.5% | 0.96 | 5e-5 |

  With LSF attenuation (R = 1800), p < 5e-5 needs about 0.5%. So the primary test's own threshold is about 0.2–0.3%
  observed, or about 0.5–0.8% intrinsic. RESULT.md quotes only A50 (0.69%) and says "~0.5%" without a power curve.
  Give the power curve of the primary test, not just the detection fraction. Note that the deficit pulls the baseline to
  0.38, so the test is less powerful than the curve implies at small A.
- **MAJOR (anchor the amplitude)** The authors never relate their injected A to BT16's actual amplitude. BT16 p.10 (in
  `PRIOR_ART_NOTES.md`) states "a few times 1e-5 of the total energy", which is A ≈ sqrt(2·few×1e-5) ≈ 0.6–1% in the
  SDSS frame. That is about A50. Injecting into the SDSS BT16 spectra to calibrate the modulation amplitude the
  statistic implies would answer whether the test is relevant to BT16's claim. At the quoted amplitude, per-star
  detection is only about 50%, so the paper's null is borderline for per-star confirmation. The rank test is a
  stronger statement than the per-star detection counts.
- **MAJOR (C2 failure vs the null)** C2 failing undermines the null less than the SDSS-frame wording suggests (the null
  uses the same statistic on stars and controls), but more than RESULT.md admits. If this pipeline cannot reproduce
  BT16's own SNR scale or per-star SNRs (ρ = 0.18), then "no excess" is a null for this statistic and not for BT16's.
  RESULT.md already says so at `:89-90`. Make that the lead statement, not a footnote. The frozen rule (`FREEZE.md:65`)
  says to report the LAMOST result as conditional on this.
- **MINOR** `RESULT.md:62-64`. The estimate of ~100 expected detections (1% × 20,000 × 0.5) uses a per-star A50 measured
  on S/N ≥ 10 controls applied to S/N > 30 stars (more sensitive) without the LSF attenuation. It is not conservative or
  anti-conservative in a clear direction. State the assumptions.
- **MINOR** The injection uses one phase across the whole spectrum and uniform amplitude, and a real signal (e.g. a
  line-spacing component, a wavelength-dependent modulation) would not. This should be listed under "What this does and
  does not show".

## 4. Primary permutation test, secondary tests, all-spectra null

- **Primary: correct.** The star is swapped with one of its controls, ranked against the other 50, with exact ties
  handled. Resolution is about 1e-5, adequate for the threshold 0.001. The null mean r is 0.5 and the SD is 0.039.
  `test_primary.py` is a real calibration test.
- **MINOR** `primary.py:65-81` (all-spectra null). The null draws each spectrum's rank independently from the leave-one-out
  control ranks. Repeat spectra of the same star are correlated, so the null variance is underestimated and the p-values
  are too small, in the direction of the deficit (`p_low_side` = 4e-5 is not trustworthy). The upper-side p = 0.99997 is
  conservative. Do not quote `p_low_side`, or compute a star-level null.
- **MINOR** The Fisher test (`primary.py:57`) on 58 stars vs 2,900 controls with 0 detections in both is vacuous: p = 1
  and no information. Say so.
- Controls are not independent across stars: 3,245 unique controls for 3,250 slots, so a few are shared. This is
  negligible.

## 5. The post-hoc deficit

- Handled mostly honestly: it is labeled post hoc, "an open oddity", and the two-sided p (≈0.002) is recomputed from the
  frozen null. I reproduce lower p = 0.0010 and z = -3.1.
- **MAJOR** `RESULT.md:17-19` calls the pattern "expected if the stars were picked out by noise and sampling". Noise
  selection predicts r = 0.5, not 0.38. The deficit is, by the authors' own account, not noise-like. The claim is
  unsupported on its own terms and contradicted by the deficit. The weak Spearman ρ = -0.09 does not separate "noise
  selection" from "a real but weak modulation, undetectable per star": at A50 the SDSS and LAMOST per-star SNRs would
  also be nearly uncorrelated. Delete the sentence, or restrict it to "consistent with the null".
- **Not an artefact of best-S/N selection:** the 27 non-best spectra of the same stars (S/N(g) ≥ 10) give mean r = 0.40
  (SE 0.06), so the deficit persists in independent epochs. That points to a property of the star set or of the
  control matching, not of one observation. Note that they share the same control sets, so they are not independent
  of control-matching quirks.
- Candidate explanations the authors did not test:
  - Controls are matched on LASP parameters and S/N(g) only. Not matched: magnitude, plate or plan, fibre or
    spectrograph, extinction, and S/N in r and i. BT16 stars sit on 52 plans, and control window SNR depends on S/N (ρ
    = 0.33), on [Fe/H] (0.14) and on spectrograph (median 1.84–2.19 across the 16 spectrographs).
  - My decomposition: the deficit is in the numerator, not the noise. Mean r for the raw peak amplitude is 0.43 and for σ
    is 0.50 (both are flux-scale dependent). A deficit in absolute peak power at fixed noise suggests a difference in
    line power at this delay between BT16 stars and controls, for example from rotation, binarity or α enhancement,
    which the parameter matching does not control.
  - Selection on a ratio statistic with a local-noise denominator: stars chosen for a low local σ in SDSS (smooth, low
    line power) may have lower line-driven power at the window in LAMOST too. This is a hypothesis to test, not a result.
  - Look-elsewhere: the window is the lowest of the 21 delays (0.38 against 0.44–0.57). The window is pre-registered
    but the direction is not, and the post-hoc factor of 2 for two-sidedness is only partial. If the minimum over
    21 delays were considered, the p would be about 0.04.
- **MINOR** The deficit shrinks on regridding (0.38 → 0.45). The authors treat that as possibly telling, but C4 also
  coarsens the sampling (1.3e-4 dex vs 1e-4) and so lowers the power everywhere. It does not isolate a cause.

## 6. Wording and overclaiming

- **MAJOR** `RESULT.md:1` and `:8` ("**No.**", "do not reappear in LAMOST"). The headline answers for the BT16 stars in
  general, but only 58 of 228 (25%) were testable. State "58 of 228" in the headline and say that the limit applies
  at intrinsic amplitudes of about 1% or more.
- **MAJOR** `RESULT.md:17-19`. Remove or rewrite "expected if the stars were picked out by noise and sampling"; see §5.
- **MINOR** `RESULT.md:66-69`. "This is what a line-spacing origin (Hippke 2019) predicts" and "BT16's spectral-type
  pattern ... appears here in stars nobody selected" go further than the data. A population-wide window excess in F–K
  stars is also what a pipeline artefact (the interpolation onto the equal-ν grid, a shared sampling structure) would
  give. No synthetic line-list control was run through the pipeline. Say "consistent with".
- **MINOR** `RESULT.md:65`. "36 times": the table gives 0.36% against 0.01%; from the CSV I get 0.36% against 0.011%, a
  factor of about 33. Both off-window and window counts are small.
- **MINOR** "none of 2,900 control spectra" is consistent with the matched controls; the file has 3,245 unique spectra.

---

**Summary of what is solid:** the pipeline is correct and calibrated, the primary test is correct, and no excess was
seen at the BT16 window for 58 stars. **What must change:** the sensitivity statement (post-LSF A50 versus intrinsic;
the Isaacson comparison), the C2 explanation (my test refutes it), the SDSS "carries over" wording, and the "noise and
sampling" sentence.

VERDICT: REVISE
