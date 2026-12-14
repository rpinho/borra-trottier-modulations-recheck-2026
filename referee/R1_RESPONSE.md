# Response to referee round 1

All MAJOR points were accepted. The decision and the frozen numbers are unchanged; the wording, the sensitivity and the
C2 disclosure changed.

- **C2 explanation wrong.** Agreed and re-checked: BT16's fixed-box estimator gives a median of 3.30 (r = 0.985 to our
  SNR). The sentence is removed; the gap is now reported as unexplained, with the candidates stated
  (RESULT.md "Controls"; correction appended to results/CONTROLS_SUMMARY.md).
- **SDSS "carries over" is circular.** Removed from the headline; stated as expected from selection.
- **Sensitivity ignores the LSF.** Added `run_snr.py --mode inject_lsf` (Gaussian LSF, R = 1800 LAMOST, 2000 SDSS).
  Intrinsic per-spectrum A50 ≈ 1.4% (results/sens/c1_lsf_*). The Isaacson comparison is rewritten.
- **A50 is the wrong summary.** Added the primary-test power curve, observed-frame and intrinsic (results/sens/power_*):
  p = 6e-5 at 0.5% intrinsic.
- **Anchor the amplitude.** Intrinsic injections into 120 SDSS control spectra: 0.5% → median SNR 3.5, 1% → 6.4. So
  BT16-like SDSS SNRs (3.9 ours, 5.2 theirs) correspond to 0.5–0.8% intrinsic, where the LAMOST test has p ≤ 6e-5.
- **C2 failure as the lead.** The headline now says the null is for our statistic and conditional on C2.
- **"Noise and sampling" sentence.** Removed.
- **Headline scope.** Now "58 of 228" in the title and the answer.
- MINOR: A3 caveat added; C4 without injection disclosed; all-spectra lower p no longer quoted; Fisher stated as
  uninformative; "consistent with" line spacing; 33×; single-phase injection limitation listed; ~100 estimate
  assumptions stated; referee's untested deficit explanations listed (spectrograph, magnitude, rotation/binarity/α).

## Added after round 1 (not requested by the referee)
Two further independent looks at the BT16 stars, each frozen as an amendment before its own spectra were opened:
A4 (DESI DR1, 26 stars) and A5 (SDSS repeat epochs with same-plate controls, 52 stars). See RESULT.md.
