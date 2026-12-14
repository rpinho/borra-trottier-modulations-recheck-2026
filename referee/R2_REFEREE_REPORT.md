# Referee report (blind, round 2): BT16 stars in LAMOST DR10, DESI DR1 and SDSS repeat epochs

Scope: FREEZE.md, AMENDMENTS.md (A1–A5), RESULT.md, CONTROLS_SUMMARY.md, scripts/, results/, referee/ (round 1 and the
response). Git history was not available. I built a venv outside the repo and scratch scripts in `/tmp/refw`.

**What I re-ran**
- `bt_fft.window_snr` on 15 random spectra from `a5_spectra_snr.csv` and on 6 DESI spectra. All 21 match the tables exactly.
- A5 primary: 52 stars, mean r = 0.549, upper p = 0.132 (200k draws). The repo has 0.549 and 0.131. Correct.
- A4 primary: 26 stars, mean r = 0.473, upper p = 0.676. The repo has 0.473 and 0.676. Correct.
- The A4/A5 injection code (`desi_run.py:30-35`, `a5_power.py:19-21`). The attenuation exp(−2π²σ_ν²t²), with
  σ_ν = ν/(2.3548·R), is the right Gaussian-LSF factor. R = 2000 is conservative for DESI. The power numbers follow from it.

**Could not check:** the 24,000 C5 spectra (table only); the LAMOST fetch and cross-match (no network); that the amendment
dates are true; `bt_fft_b.py` beyond its agreement table. I did not re-run the round-1 sensitivity files (`results/sens/`)
other than by reading them and checking that they are consistent with the RESULT.md tables.

---

## Round-1 MAJOR points

| R1 point | Status |
|---|---|
| C2 SNR-scale explanation wrong (noise estimator) | **Resolved**: sentence removed, correction appended (`CONTROLS_SUMMARY.md:Correction`). See new M1: the replacement explanation is itself unsound. |
| SDSS "carries over" circular | **Resolved**: now stated as selection (`RESULT.md:~99`). |
| Sensitivity ignores LSF; Isaacson comparison | **Resolved**: LSF-attenuated injection, observed and intrinsic A50 both reported. |
| A50 is the wrong summary for a rank test | **Resolved**: primary-test power curve added (`RESULT.md` "Power of the primary test"). |
| Amplitude not anchored to BT16 | **Resolved in method**: SDSS calibration table (0.5% → 3.5, 1% → 6.4). New caveat M1: it anchors to our SNR scale, not BT16's. |
| C2 failure not the lead | **Resolved**: the answer paragraph now states the null is for "our" statistic, conditional on C2. |
| "noise and sampling" sentence | **Resolved**: removed. |
| "58 of 228" scope | **Resolved**: in the answer, but see M3 on the title. |

## 1. Frozen before outcome? (A1–A5)

No FATAL problem. A1–A3 are as in round 1. A3's disclosure (200 population spectra scored at the window before A3) was
added (`RESULT.md` last bullet of C5).

- **A4, A5 are plausibly frozen before their own data**, and the code is consistent with their text: control rule, S/N
  match, ratio 0.67–1.5, p < 0.01, one-sided FREEZE statistic, reported-regardless items. Both are post-LAMOST-outcome. Both
  were also decided after the authors knew that the 228-star cross-matches existed (`data/raw/other_surveys/...`).
  That is fine, but the threshold p < 0.01 was set post-outcome and the nulls are not "pre-registered" in the FREEZE sense.
  The title and table lead should say "A4/A5 frozen after the LAMOST outcome" (the body does).
- **MINOR** Counts drift from the amendment text with no reconciliation. A5 says 90 spectra of 57 stars
  (`AMENDMENTS.md:A5`); RESULT says 87 of 55; the primary has 52 and the paired test 53. The difference is plausible
  (zwarning, <5 controls, failed SNR), but A5 promises "dropped and reported" and the dropped stars are not listed. A4 says 27
  stars, 26 tested; that drop is reported (`a4_desi_summary.json`).
- **MINOR** The A5 text "(the) K = 10 other spectra ... nearest in snMedian" is implemented
  (`sdss_repeats.py:34-43`) but with extra, unstated filters: `fiberid != t.fiberid`, `zwarning == 0`, and a 3″
  exclusion around all BT16 positions. All sensible and identical for every star, so harmless.

## 2. Pipeline fidelity and C2

- **MAJOR (M1) The C2 explanation "regression to the mean" cannot apply to these spectra, so the scale gap remains
  unexplained and weakens what A5 can mean.** `RESULT.md:96-97` lists regression to the mean (and DR8→DR17 reduction) as
  candidates. For the original spectra, regression to the mean is not available: it needs a fresh noise draw, and C2
  re-measures the same photons. In `results/a5_spectra_snr.csv` the 54 original spectra carry run2d 104 (40) and 26 (14), the
  same reduction families BT16's DR8 data came from (I believe DR8 SDSS-I/II = 26 and BOSS/SEGUE = 103/104; the authors
  should verify and say so). If so, the reduction-change candidate is also weak. What remains is a difference in the
  *statistic*: a median of 3.9 vs 5.2, ρ = 0.18, and 3.5% vs 100% above 5.0. This means the pipeline is not measuring
  BT16's quantity on BT16's own data. Consequences:
  1. "Reproduce BT16" (C2) is unmet and the cause is unknown; the authors should say the cause is *unknown and probably
     in our implementation of their statistic* (e.g. flux/grid/smoothing/N-index convention), not offer regression to the mean.
  2. Every amplitude anchor of the form "our SDSS SNR 3.9–5.2 ↔ 0.5–0.8% intrinsic" (`RESULT.md:~34-37`) is anchored to our
     scale. BT16's own SNR of 5.2 on *their* scale may correspond to a different amplitude. The sentence "a real modulation
     as strong in LAMOST as BT16 report it in SDSS would have been seen" is not supported at that strength; say "as strong as
     our statistic puts it".
  3. A5's non-persistence is a statement about our statistic's value at the window, which on BT16's originals shows only a
     modest excess (median 4.0 vs 2.9; only 3 of 54 > 5.0).
- The delay scale, DFT bins, A2 window and A1 local box are correct (checked in round 1; unchanged).

## 3. Controls and sensitivity

- C1 / power are now correctly measured and reported in both frames. Intrinsic LAMOST A50 ≈ 1.4% per spectrum, ≈ 0.5% for the
  rank test. Resolved.
- **MAJOR (M2) "each with power at intrinsic amplitudes of 0.3–0.5%" (`RESULT.md:11`) is true only for A5.** A5 reaches
  p = 2e-4 at 0.3% intrinsic; DESI was tested only at 0.5% and 1%; LAMOST reaches p = 6e-5 only at 0.5% intrinsic (the
  0.3% number in the LAMOST table is in the *observed* frame, and 0.3% intrinsic after the LSF is far weaker). Write "0.5%
  (A5: 0.3%)". Also the DESI column "p with 0.5% injected < 1e-5" is shown without a smaller amplitude, so the DESI test's
  floor is not known.
- **MINOR** The C1/power injections are one phase, a uniform amplitude across all wavelengths, and no stellar-line
  interaction. Listed, fine. Nothing here is a test of a modulation that only exists in some exposures. The A5 reading
  relies on exactly that kind of signal (see §6).

## 4. Primary permutation test, secondary tests, all-spectra null

Unchanged and correct (round 1). The all-spectra lower-side p is no longer quoted, and the Fisher test is flagged as
uninformative. **Resolved.**

## 5. The post-hoc deficit

Handled honestly (labelled post hoc, two-sided p ≈ 0.002, look-elsewhere p ≈ 0.04, untested explanations listed).

- **MINOR** `RESULT.md:130`: "DESI shows no deficit, which makes the LAMOST deficit below look specific to LAMOST." Not
  supported. DESI mean r = 0.473 with SE 0.057 (n = 26); LAMOST 0.381 with SE 0.039. The difference of 0.09 has z ≈ 1.3, and
  the DESI value is consistent with both 0.5 and 0.38. The two samples also overlap in 12 stars (LAMOST r on the DESI stars:
  0.40; on the rest: 0.38). Delete or say "DESI is consistent with either".
- Missed explanation (testable, not tested). Our statistic has almost no test–retest reliability. Using the repo's own
  tables: LAMOST star-to-star epoch-to-epoch Spearman ρ = −0.23 (21 stars with two spectra), SDSS repeat-vs-repeat
  ρ = −0.01 (16 stars), original-vs-repeat ρ = −0.10 (A5). If the window SNR is dominated by exposure-level noise, then the
  deficit in the best-S/N LAMOST spectrum and its persistence in the 27 other spectra (r = 0.40) are best read as a
  property of the **matching** (controls vs stars, e.g. the plate/spectrograph/observation-date structure the authors list) and
  not of the star. A permutation across plates/spectrographs (control r computed against controls from the *same* plan or
  spectrograph) would tell this. Not required for the null, but the "open oddity" is more likely a controls issue than a
  stellar one. Unchanged advice from round 1.

## 6. Is "selection on a single-exposure fluctuation" supported (A5)?

Partly.
- Supported: the excess on the original exposures (r = 0.861) disappears in other epochs (0.549, p = 0.13). The paired median
  falls 3.99 → 2.87 (to the control median 2.76). A persistent modulation above ~0.3–0.5% intrinsic is excluded for 52 stars.
  The A5 test is fair (same-plate, same-night controls, so plate/spectrograph/reduction are matched) and computed correctly.
- **MAJOR (M3) Wording over-specifies and over-generalises.**
  1. "Single-exposure fluctuation" and "noise" are not distinguished from an instrument or reduction systematic that changes
     between plates/nights (sky subtraction, telluric or flux-calibration residuals, fibre-specific behaviour), or from a
     time-variable astrophysical signal. The authors' own parenthesis "plus anything that changes between exposures" concedes
     this, but the line "That is what selecting the high tail of a single-exposure fluctuation looks like" reads as a
     noise statement. BT16 found ~228 spectra above 5.0 in 2.5 million: a pure Rayleigh tail would give ~30 by my estimate
     (≈ 2.5e6 × ~3 bins × e^(−12.5)), so the selected tail is heavier than white noise. A heavy tail is exactly what a
     **systematic** gives. Say "an exposure-dependent effect, not shown to be photon noise".
  2. The 41 different-plate repeats give r = 0.574 (p = 0.067) vs 0.480 for same-plate repeats (n = 12). Neither is
     significant, but they are not zero-power at a small persistent excess; say "no evidence of persistence" and not that a
     persistent effect is excluded below 0.3–0.5%.
  3. Because the statistic is not BT16's (M1), "the peak does not repeat" in the **title** and the A5 reading refer to
     our window SNR, not BT16's peak. The body says so once (`RESULT.md:~15`); the title does not.
  4. `RESULT.md:197`: "105 distinct BT16 stars ... none shows the peak again" reads as a per-star statement. The tests are
     population rank tests and per-star detection power is ≈ 30–50% at BT16-like amplitudes (LAMOST A50 ≈ 0.7% observed, 1.4%
     intrinsic). Replace with "no population-level excess in any independent sample; per-star detection was not the test".
     The "105 distinct" count (58 + 26 + 52 with overlaps) is not reproducible from a table; add one.

## 7. Wording / things that would mislead

- **MINOR** `RESULT.md:1` title: add "58 + 26 + 52 stars", "our statistic", and "(A4, A5 frozen after the LAMOST outcome)".
- **MINOR** "The three looks are independent" overlaps stars (12 of the 26 DESI stars are LAMOST stars; 9 are in the A5 set); only the
  noise is independent, the star samples overlap. Fine for "105 distinct", not for "three independent looks" in a joint
  sense.
- **MINOR** The statement that BT16's "a few times 1e-5 of the total energy ≈ 0.6–1%" is converted to amplitude with an
  unstated formula; show it.
- Nothing else in the revised text overclaims ("rules out" no longer appears). The phrase "expected if the stars were picked out
  by noise and sampling" is gone.

## Summary

The LAMOST test, the A4 test and the A5 test are each correctly computed, fair, and consistent with their amendments. The
null is credible for **our statistic** at about 0.5% intrinsic amplitude (0.3% in A5). The residual problems are about what
that null is a null *of*: the pipeline does not reproduce BT16's own SNRs on BT16's own spectra, the offered explanation
(regression to the mean) cannot work for the same photons, and the A5 interpretation ("single-exposure fluctuation") and the
headline wording go beyond what the data separate. No FATAL problem. Three MAJOR wording/disclosure items (M1–M3), all fixable
without new runs, apart from an optional check of why the SNR scale differs.

VERDICT: REVISE
