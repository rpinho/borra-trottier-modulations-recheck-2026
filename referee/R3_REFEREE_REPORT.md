# Referee report (blind, round 3, final): BT16 stars in LAMOST DR10, DESI DR1 and SDSS repeat epochs

Scope: FREEZE.md, AMENDMENTS.md (A1–A5), RESULT.md, results/CONTROLS_SUMMARY.md, scripts/, results/, referee/ R1 and R2
reports and responses. No git history. I built a venv outside the repo (`/tmp/r3v`) and ran scratch scripts from there with `python -I`.

## What I re-ran
- `bt_fft.window_snr` on 20 random A5 spectra: max difference from `a5_spectra_snr.csv` 2e-14. On 6 DESI BT16 and 6 DESI control spectra: exact.
- A5 primary from `a5_spectra_snr.csv`: 52 stars, mean r 0.5491, upper p 0.133 (200k draws). Repo: 0.5491, 0.131. Correct.
- A4 primary from `a4_desi_*.csv`: 26 stars, r 0.4728, p 0.673 (repo 0.676). Correct.
- A4 controls obey every frozen rule. All 506 are specprimary STAR, same subtype and program as their star, within 1.39° (max) and |ΔRV| ≤ 148 km/s, with S/N ratio 0.68–1.47. None is a BT16 star or is used twice.
- A5 controls: none is a BT16 spectrum. No repeat shares plate+MJD with its original. Group sizes: median 10, min 2 (those with <5 are dropped).
- Synthetic check of the DESI-style grid (3600–9824 Å, 0.8 Å): injected 0.5% gives SNR 22, 1% gives 42, white-noise baseline 1.4. The estimator responds linearly and the DESI wavelength array is monotonic, so the grid is handled correctly.
- Overlap table: `star_coverage.csv` gives 58 + 26 + 52 and a union of exactly 105. Verified.
- LAMOST controls: window SNR of controls rises with S/N(g) (ρ = 0.33, n ≈ 3,245). The frozen S/N matching is therefore needed. The BT16 median S/N(g) is 27.5 against 26.2 for controls, which would bias r upward, not produce the deficit.

**Could not check:** the 24,000 C5 spectra; the LAMOST/SDSS/DESI fetches and cross-matches; that amendment dates are true;
whether the SDSS files are byte-identical to BT16's DR8 inputs; `bt_fft_b.py` beyond its agreement table; LAMOST spectra of the
primary run (I did not re-run all 3,300).

## Status of earlier MAJOR points
| Point | Status |
|---|---|
| R1: C2 noise-estimator explanation | Resolved (retracted, correction in CONTROLS_SUMMARY) |
| R1: SDSS "carries over" circular | Resolved (stated as selection, RESULT.md:119–121) |
| R1: sensitivity ignores LSF; Isaacson comparison | Resolved (observed and intrinsic A50) |
| R1: A50 wrong summary for a rank test | Resolved (primary-test power table) |
| R1: amplitude anchor | Resolved in method, with new caveat F2 below |
| R1: C2 failure not the lead | Resolved (section "What the null is a null of") |
| R1: "noise and sampling" sentence; "58 of 228" scope | Resolved |
| R2 M1: what the null is a null of | Mostly resolved. The new wording is itself wrong in one sentence (F1) |
| R2 M2: power floors per sample | Resolved (table at RESULT.md:30–35). The power definition is still too generous, see F3 |
| R2 M3: A5 wording, title, per-star language | Resolved apart from the points in F4 and F6 |

## 1. Frozen before outcome?
No FATAL problem. A1–A3 are internally consistent with pre-outcome status and the disclosed A3 leak (200 population spectra
scored at the window before A3) is stated (RESULT.md:198). A4 and A5 are plausibly frozen before their own data and the code
implements their text. Checked: control rule, S/N ratio 0.67–1.5, K, drop thresholds, one-sided FREEZE statistic, p < 0.01
threshold, reported-regardless items. They are openly post-outcome (RESULT.md:3–6, title). Undisclosed filters in A5 are now disclosed (RESULT.md:138–141).
- MINOR: the A5 and A4 power checks, the DESI 0.3% injection, and the literal-BT16 variant are post hoc. The text says so for the variant and for the "sensitivity" in general (line 8). The Answer table (lines 30–35) mixes frozen and post hoc columns without marking them.

## 2. Pipeline and window statistic
Correct. DFT delays t_k = k/(n·δν), the A2 window and the A1 250-bin local box are as the amendments say, and the code
(`bt_fft.py:40–70`) matches. The Rayleigh calibration (C3) holds. Both implementations agree. The A4/A5 injection factor
exp(−2π²σ_ν²t²) with σ_ν = ν/(2.3548 R) is the right Gaussian-LSF attenuation. DESI R = 2000 is conservative.

## 3. Controls and what the null is a null of
**F1 – MAJOR. "It is not regression to the mean, because these are the same spectra" (RESULT.md:15, CONTROLS_SUMMARY.md:39) is wrong as stated.**
Regression toward the mean does not need a new photon draw. BT16 selected the tail of the *BT16 statistic*. Our statistic
differs from theirs in many details (flux convention, masking, trim, interpolation, noise box), so on the same spectra it is
a correlated but different variable, and the selected tail regresses on it. The authors' own variant shows this: moving closer
to a literal reading raises the median from 3.90 to 4.70 and the count above 5.0 from 8 to 81 of 228. The remaining gap is
what one expects if the residual implementation differences are uncorrelated noise on the tail. Also, "the same spectra" is
not established: RESULT.md:16 says byte-identity was not checked. The Spearman ρ = 0.18 (and 0.11) between our values and
BT16's quoted values is almost uninformative, because the quoted values are range-restricted to 5.0–6.1. Fix: say the
cause is unknown, that implementation-level regression is the leading candidate and is untested, and drop the "ρ = 0.18" as evidence of lack of reproduction.
Impact on the null is as already stated (our statistic, not BT16's), but the false sentence must go.

**F2 – MAJOR. The amplitude anchor is selection-inflated and presented as BT16's signal.** RESULT.md:229–230 ("our SDSS
calibration puts BT16's signal at roughly 0.5–0.8%") and lines 51–57 use the median window SNR of the stars *on the exposures
they were selected from* (3.9; A5 originals 4.04 against 2.87 for controls). Under any hypothesis in which the peaks are partly
noise, that is a winner's-curse number, and a real persistent amplitude would be smaller. The repeat spectra are the unbiased
estimate: their median is 2.87 against 2.76 for controls, i.e. an excess at or below the 0.3% power floor. Say "a signal as
strong as the selected SNR implies", not "BT16's signal is 0.5–0.8%". The claim "would have been seen in LAMOST" (line 57) holds
only for that selected-size signal carried by essentially every star.

**F3 – MAJOR. Power is computed for a signal present in *every* tested star; no mixture power is given.** The injection
(`desi_run.py`, `a5_power.py`, `results/sens/power_lsf_*`) puts the same modulation into all stars. BT16 listed 228 stars
selected from 2.5 million on a noisy statistic, and any real-signal hypothesis has only a fraction f of them truly modulated.
From the repo's per-star LAMOST injections I get mean r for 0.5% intrinsic in a fraction f of the 58 stars (rest actual):
f = 0.2 → 0.436; f = 0.33 → 0.472; f = 0.5 → 0.519 (z = 0.5 against the null, p ≈ 0.3). For 1%: f = 0.2 → 0.485, f = 0.33 → 0.553.
None would reach p < 0.001. For A5 (SE ≈ 0.040), p < 0.01 needs a mean-r shift of ≈ 0.09, i.e. f ≈ 19% at 0.5% and ≈ 41% at 0.3%.
The literal-variant A5 value (0.576) is consistent with a persistent subset of about 20%. "What this does and does not show"
(RESULT.md:227–236) and the Answer table should state this: the tests exclude a modulation carried by most of the listed
stars at ≥ 0.5%, not a modulation in a minority or below that size. Add a mixture-power line per sample.

**F4 – MAJOR (disclosure). A5 is not a clean null in the authors' own two statistics.** Repeats r = 0.549 (p = 0.13) in the
frozen statistic and 0.576 (p = 0.041) in the literal variant; other-plate repeats 0.574 (p = 0.067). All above 0.5. With the
frozen p < 0.01 rule the decision is "no persistence detected", which is correct, but "no evidence of persistence" (RESULT.md:158–159)
and the title's "no excess" are stronger than 1.2–1.8σ point estimates above 0.5 in three splits support. Write "no significant
excess; point estimates 0.55–0.58, not excluded at a persistent-subset level of ~20%". Also move the literal-variant p = 0.04 from line 150 into the Answer table.

C1 is correctly measured (A50 = 0.69% observed, ≈ 1.4% intrinsic per spectrum with R = 1800). Observed-frame A50 is
irrelevant to a BT16-like signal after LAMOST's LSF, and the authors now say so. The C2 failure limits the null to "our
statistic" and the document now says so up front. C4 has no injected signal (stated).

## 4. Primary test, secondary tests, all-spectra null
Permutation test correct (swap with one control; leave-one-out ranks; one-sided, 100k draws). Fisher tests are
declared uninformative. The all-spectra null treats repeat spectra as independent and only its upper p is quoted. Fine.

## 5. The post hoc deficit
Handled honestly: labelled post hoc, two-sided p ≈ 0.002, look-elsewhere p ≈ 0.04, untested candidates listed. I tested
three more candidates and found nothing: BT16 stars are not lower in snri/snrg than controls enough to matter (1.82 vs 1.95; per-star
r against that ratio ρ = −0.01); their S/N(g) is slightly higher (27.5 v 26.2, wrong sign); per-star r against S/N(g) ρ = 0.20 (p = 0.14).
- MINOR: the deficit lowers the baseline of the LAMOST power test by ≈ 0.12. Injected signals are added to that baseline, so
  the 0.3% LAMOST result (p = 0.45) partly reflects it. If the deficit is a property of the control set, true sensitivity is
  better than quoted; if it is a property of the stars, as quoted. Say which.
- MINOR: test–retest reliability of the statistic (LAMOST ρ ≈ −0.23, SDSS repeat-vs-repeat ≈ 0, A5 orig-vs-repeat −0.10)
  is a missing context for both the deficit and the A5 "does not predict the next" sentence (line 151–152). Under tail
  selection the original-vs-repeat correlation is range-restricted and has little power. Delete or qualify "one exposure's SNR does not predict the next one's".

## 6. A4 and A5: fair, frozen, correct, and is the A5 reading supported?
- Fair: yes. DESI controls are S/N-, subtype-, program-, sky- and RV-matched; A5 controls share the plate and night.
  Both use the unchanged FREEZE statistic. DESI's control S/N is measured before any window statistic (`desi_run.py:48–60`).
- Frozen: text and code agree; dates cannot be verified.
- Correct: reproduced (above).
- DESI power: floor 0.5% intrinsic (0.3% p = 0.05, `a4_desi_summary.json`). With n = 26 the SE is 0.057; the test is not informative about a deficit or a small excess.
- A5 reading: "points to an exposure-dependent effect … not shown to be photon noise" (RESULT.md:152–155) is supported
  (originals 0.861 → repeats 0.549, paired median 3.99 → 2.87). It does not separate noise from systematics or time-variable
  signal, and the text says so. Caveats are in F3/F4. The tail argument "BT16's ~228 above 5.0 among ~2.5 million spectra are
  more than white noise would give (the referee estimates ~30)" (lines 156–157) must not cite a referee in a released document, and it cuts both
  ways: C5 shows ordinary F2–K1 stars already have a tail above 4 about 33× the off-window rate from line structure, so a heavy tail is also
  what Hippke's explanation predicts. State the estimate yourself with its formula, or drop it.
- MINOR: all 54 original spectra are run2d 26 or 104, but 5 of the 87 repeats are `v5_13_2` (a different reduction). Controls follow their plate so matching holds, but this should be noted.

## 7. Wording
- RESULT.md:1 title is accurate about "our implementation" but "no excess … of 105 of their stars" reads as per-star coverage; fine with the Answer-table caveats, once F3 and F4 are added.
- RESULT.md:57 and :229–230: see F2.
- RESULT.md:15: see F1.
- "rules out" and "noise and sampling" no longer appear. Good.
- RESULT.md:164: "DESI is consistent with both no deficit and the LAMOST deficit" is correct.
- The A5 "reading" lines 152–155 are appropriately hedged.

## Summary
The computations are right, the amendments are consistent and honestly post-outcome, and the claim has been reduced to what it
supports: no population-level excess in our statistic, at ≳ 0.5% intrinsic amplitude if most listed stars carry it. Four
MAJOR items remain, none requires a new run beyond a short mixture-power table and all are wording/disclosure: F1 (a false
sentence about regression), F2 (selection-inflated amplitude anchor), F3 (power only for all-star signals), F4 (A5 point
estimates above 0.5 and the literal-variant p = 0.04 are under-stated). No FATAL problem.

VERDICT: MINOR REVISION
