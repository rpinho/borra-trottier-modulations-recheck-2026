# Prior art and method reconstruction: Borra & Trottier (2016) periodic spectral modulations

Compiled 2026-12-13 from public sources only. Raw files: `data/raw/prior_art/` (PDFs, text extractions `*.txt`, tables, GitHub copies).
Tags: **[SRC]** = stated by the cited source (page numbers are the arXiv PDF page numbers printed on the manuscript); **[INF]** = my own inference or arithmetic.

## 0. Bibliography (verified via arXiv API + Crossref)

| Key | Paper | arXiv | DOI / journal |
|---|---|---|---|
| BT16 | Borra & Trottier, "Discovery of peculiar periodic spectral modulations in a small fraction of solar type stars" | 1610.03031 (v1 only) | 10.1088/1538-3873/128/969/114201, PASP 128 (969) 114201, 2016-10-13 |
| B10a | Borra, "Spectral signatures of ultra-rapidly varying objects in spectroscopic surveys" | 1003.3393 | 10.1051/0004-6361/200913878, A&A 511, L6 (2010) |
| B10b | Borra, "A novel technique to observe rapidly pulsating objects using spectral wave-interaction effects" | 1004.4918 | 10.1088/0004-637X/715/1/589, ApJ 715, 589 (2010) |
| B12 | Borra, "Searching for extraterrestrial intelligence signals in astronomical spectra, including existing data" | 1210.5986 | 10.1088/0004-6256/144/6/181, AJ 144, 181 (2012) |
| B13 | Borra, "Discovery of periodic modulations in the optical spectra of galaxies, possibly due to ultra-rapid light bursts..." | 1308.5611 | 10.1088/0004-637X/774/2/142, ApJ 774, 142 (2013) |
| I18 | Isaacson, Siemion, Marcy, Hickish, Price, Enriquez, Gizani, "The Breakthrough Listen Search for Intelligent Life: No Evidence of Claimed Periodic Spectral Modulations in High Resolution Optical Spectra of Nearby Stars" | 1812.02258 | 10.1088/1538-3873/aaeae0, PASP 131, 014201 (published online 2018-12-04; issue dated 2019, so it is often cited as "Isaacson et al. 2019") |
| H19 | Hippke, "Periodic Spectral Modulations Arise from Non-random Spacing of Spectral Absorption Lines" | 1901.00523 | 10.1088/1538-3873/aafbac, PASP 131 (997) 034502 (2019) |
| TL17 | Tamburini & Licata, "Can the periodic spectral modulations of the 236 SETI candidate Sloan Survey stars be due to Dark Matter effects?" | 1611.02586 | 10.1088/1402-4896/aa7be1, Phys. Scr. 92, 095001 (2017) |
| TL22 | Tamburini & Licata, "Ultrafast modulations in stellar, solar and galactic spectra: Dark Matter and numerical ghosts, stellar flares and SETI" | 2210.15983 (v2 2023-10-19) | journal per Semantic Scholar: *Particles* (not checked) |
| BSRC16 | Berkeley SETI Research Center press note, 2016-10-11 | n/a | https://seti.berkeley.edu/bl_sdss_seti_2016.pdf (saved) |
| Exo20 | Lacki et al., "One of Everything: The Breakthrough Listen Exotica Catalog" | 2006.11304 | ApJS (2021) |
| Borra later | B17 = arXiv 1703.06776 (JApA 38, 23); B19 = arXiv 1902.07320; Borra, Romney & Trottier 2018 = arXiv 1804.09239 (radio method); Borra 2018 = arXiv 1810.01792 (autocorrelation) | | None of B17/B19 mentions Trottier, Hippke or Isaacson (grep of the full text). I found no Borra reply to I18 or H19 on arXiv. |

## 1. The BT16 detection method (recipe), with sources

1. **Data** [SRC BT16 p.3, p.9]: "2.5 million spectra in the Data Release 8 of the Sloan Digital Sky Survey (SDSS) and the SEGUE 2 SDSS" (p.3). The analysis is credited to Trottier (2012, a thesis) and B13 (p.3). A second pass ran over SEGUE 2 (about 120,000 stars) with the threshold lowered to S/N 5.0 (p.9). The wavelength range is the full SDSS range, 380–920 nm (p.13, p.14). The blue arm covers 380–615 nm and the red arm 580–920 nm (p.13). **No masking of lines, telluric bands, the dichroic overlap or sky lines is described anywhere.** [SRC: absent]
2. **Wavelength to frequency conversion** [SRC BT16 p.3–4; B13 p.5]: ν = c/λ, and intensity is converted with Δν = cΔλ/λ² (B13). The data are resampled to equal frequency steps by **linear interpolation between the two neighbouring original SDSS pixels** (BT16 p.4). "The SDSS spectra typically contain 3900 digital samplings in the frequency domain and yield, after the FFT, 1950 independent samplings" (p.4). [INF: so the output grid has about the same number of points as the input, roughly 3900.]
3. **Continuum removal** [SRC BT16 p.4, details in B13 p.5–6]: the FFT is run on (spectrum − smoothed spectrum). B13: Matlab `smooth` (a moving average) with a "smoothing length used is equal to 2.5% of the total length of the spectrum". This suppresses the low-N region (N < 40) smoothly. BT16 does not restate the 2.5% figure; it points to B13. [INF: assume it is unchanged.]
4. **Apodization or windowing**: none described in BT16, B13 or B12. [SRC: absent] Edge handling of the moving average is not described.
5. **FFT** [SRC B13 p.6–7; BT16 p.4]: Matlab `fft`. Only the **modulus** is used. The output index N is converted to delay by t = N × 2.1538e-15 s (BT16 p.4; B13 gives 2.1e-15). That factor "can vary a little" because the pixel count varies by a few from spectrum to spectrum (p.4). [INF: 1/(ν(380 nm) − ν(920 nm)) = 2.1595e-15 s, so t = N/Δν_span.]
6. **Noise and statistic** [SRC BT16 eq.1–2, p.4–5; B13 p.7]: the statistic is Rayleigh, F(x) = 1 − exp(−x²/2σ²) (eq.1). The Fourier modulus is split into **8 contiguous boxes of 250 samples**, with σ² = Σ I_i² / 500 per box (eq.2). The last box usually has about 200 samples (B13). Then SNR = I_i/σ, using a single-sample peak. The Fourier "continuum" is deliberately not removed (p.5).
7. **Threshold** [SRC BT16 p.5, p.9]: **SNR > 5.5 for N > 250** in the DR8 run, and **5.0** in the SEGUE 2 run. (B13, galaxies: 6.5 for N < 250, and 6.0 in a 5% subsample.) Flagged spectra were then inspected by eye.
8. **Signal location** [SRC BT16 p.6]: there is an excess at 750 < N < 800, with "45 out of a total of 51" detections at N = 764 or 765. Tables 1–2 list the stars "detected with times between **1.6453 10-12 and 1.6474 10-12 seconds**" (p.6, p.9). The peak is one sample wide (p.7). The quoted stars (Fig. 3) have software SNR 6.09; a manual re-evaluation gave SNR about 11 (σ = 8.0, net I_765 about 90; p.7).
9. **The period** [SRC]:
   - t = **1.6465e-12 s** in BT16 p.32–33 (§8), printed there as "1.6465 10-13 seconds". That exponent is a **typo**: it contradicts the 1.6453–1.6474e-12 window (p.6), "1.65 10-12 seconds" (p.28), and N = 765 × 2.1538e-15 = 1.6477e-12. [SRC + INF] Your recollection of "1.6465e-13" reproduces the typo.
   - **No formal uncertainty is given.** The only width is the selection window 1.6453–1.6474e-12 s (±0.06%), i.e. P_ν = 6.0702–6.0779e11 Hz. TL17 quotes the same range as "(0.6070 < f < 0.6077) THz".
   - BT16 itself quotes the frequency period as **6.127e11 Hz** (p.20, p.26). [INF: this does not equal 1/1.6465e-12 = 6.0735e11 Hz; it looks like an internal inconsistency in BT16.] I18 uses **P_BT = 6.0692244e11 Hz** (= 1/(765 × 2.1538e-15)) and also rounds it as 6.069, 6.07 and 6.09e11 Hz.
   - In wavelength [INF]: Δλ = λ²/(c·t) = 2.77 Å at 3700 Å, 3.24 Å at 4000 Å, 6.13 Å at 5500 Å, 9.93 Å at 7000 Å and 16.4 Å at 9000 Å. The equivalent optical path difference is c·t = 494 µm. (BT16 p.13 gives an interface spacing d < 250 µm for a two-surface interference explanation.)
   - BT16 p.26: the period is "only a factor of 6 larger than the sampling resolution of the SDSS spectra". [INF: about 3.3 SDSS pixels per period at 3700 Å and about 7.9 at 9000 Å, with log-λ pixels of 1e-4 dex; about 5.1 resampled samples, since 3900/765 = 5.1.]
   - Energy in the signal: "of the order of a few times 10-5 of the total energy of the spectrum" (p.10).
10. **Validation and arguments against an instrumental or software cause** [SRC BT16 §4, p.10–18]:
    - Detections are spread at random over fibres. Only 4 of the 42 DR8 plates have 2 detections. MJD 51612–54653 (8.3 yr).
    - Blue and red halves transformed separately with an NDFT both show the peak (Figs. 18–19). An NDFT on the raw non-uniform frequencies gives the same peak as interpolation plus FFT (Fig. 20).
    - Simulated spectra (continuum plus 10^5 random Gaussian lines at R = 2000, on SDSS pixel positions) give no peak. An SDSS F-star template gives no peak (Fig. 6).
    - No galaxies or quasars are detected. Spectral-type deficits: in SEGUE 2 they expected 57 K5–K7 stars and found 0 (7.5σ), expected 19 A0 and found 1 (4.2σ), expected 39 K3 and found 7.
    - The detected fraction is about 1% of F2–K1 stars and roughly flat with median spectrum S/N (Figs. 21–22), which they argue is not the rising trend an instrumental effect would give.
    - A radial-velocity shift of 150 km/s weakens the peak by ×1.15, and 300 km/s by ×1.4 (p.26).
    - Line-comb explanation rejected because it would need 729 lines spaced by 6.127e11 Hz (p.20–21).

## 2. The star list

- **Published. Machine-readable ASCII tables are on IOPscience** (no VizieR catalogue found; the CDS site returned "Page unavailable" when queried):
  - Table 1: `https://iopscience.iop.org/1538-3873/128/969/114201/suppdata/paspaa2e60t1_ascii.txt?doi=10.1088/1538-3873/128/969/114201` saved as `data/raw/prior_art/pasp_128_114201_table1_ascii.txt` (46 rows, "Stars Detected in the SDSS Data Release 8 Survey")
  - Table 2: same URL with `t2`, saved as `pasp_128_114201_table2_ascii.txt` (182 rows, "Stars Detected in the SEGUE 2 Survey")
  - Combined clean CSV: `data/raw/prior_art/pasp_128_114201_tables1_2_combined.csv`. My independent parse of the arXiv PDF (`borra_trottier_2016_tables1_2.csv`) matches it row for row (228 rows, 0 differences).
- **Columns**: Plate ID, Fiber, MJD (−2400000), RA, Dec (decimal degrees, J2000), Spectrum (SDSS pipeline class: A0, F2, F5, F9, G0, G2, K1, K3, K5, M5), g, S/N (the software FFT-peak SNR, not the spectrum S/N). There are **no SDSS specobjid and no radial velocities**. Plate-MJD-fiber is complete for every row.
- **Discrepancy**: the tables have **228** rows (46 + 182) but the abstract says **234**. TL17/TL22 say **236**. Fig. 22 refers to "a total of 180 detections". I found nothing that lists the other 6. [INF: the gap is unexplained; treat 228 as the usable list.]
- Other oddities in the tables:
  - Table 2 contains 2 K5 stars and 1 M5 (g = 21.71), although the text says no K5/K7 were detected (p.9, p.16).
  - Two rows have g = 0.00 (1236-270, 3310-69).
  - Brightest rows: 3000-71 (g 11.4), 3005-270 (11.24), 3005-162 (12.55), 3003-282 (13.08).

## 3. Follow-ups and critiques

- **BSRC16** (press note): rated the claim **0–1 (None/Insignificant) on the Rio Scale**. It listed possible causes: instrumental optics, fringing, detector manufacture, wavelength calibration.
- **I18 (APF, PASP 131, 014201)**:
  - **Observations**: three stars observed with the APF Levy spectrometer (R = 95,000, 374–950 nm, 1″×3″ decker).
    - TYC 2037-1484-1 (plate 3005 fibre 270, V = 11.24, G2) and TYC 3010-1024-1 (3000/71, V = 10.9, F9), on 2016-10-13, 20 min each, S/N 30/pixel (60 per resolution element).
    - TYC 2041-872-1 (3005/162, V = 12.5, F9), on 2018-04-18, 15 min, S/N 22/pixel.
    - These were "all stars brighter than a visual magnitude of 14" (abstract) that the APF guider (V < 14) could acquire.
  - **Method**:
    - 70 orders (385.3–920.8 nm); blaze removed by dividing by a 39-pixel median-smoothed spectrum of the B star HR 7420.
    - Each order resampled with a cubic spline onto a uniform frequency grid; FFT modulus per order; the 70 power spectra summed with equal weights.
    - No barycentric or systemic RV correction.
  - **Result**: "does not reveal any periodic spectral modulations at the reported period, nor at any other period". No peak above "1% of the continuum intensity" at P_BT.
  - **Sensitivity** (injection of W = 1 + A sin 2π(ν−ν0)/P_BT): 10% and 3% amplitudes are clear, **1% is marginal, 0.3% is not detectable**, so the threshold is about **1% of the continuum**.
  - **Caveats they list**: the source may be time-variable; or "low level instrumental periodicity, at the few percent level" in some SDSS spectra.
  - [INF: I18 never states the amplitude of the BT16 signal in % of continuum, so "sufficient sensitivity" rests on an S/N argument (p.4), not on a measured BT16 amplitude.]
- **H19 (PASP 131, 034502)**: the peaks "originate from the non-random spacings of spectral absorption lines".
  - Recipe: convert to uniform frequency, subtract a sliding median of 1–5% (3% in the code), then Lomb-Scargle or FFT. Code at https://github.com/hippke/pulses (README and `make_figure.py` saved).
  - A Kurucz synthetic solar spectrum degraded to "R = 4,000" over 380–920 nm has its highest peak exactly at the B13 galaxy period, 1.09e-13 s.
  - In a high-S/N Jungfraujoch solar spectrum, the **1.64e-12 s** period "coincides with a peak ... significantly above the noise floor". A re-reduced SDSS spectrum of TYC 2041-872-1 shows a prominent peak "near one of the claimed periods".
  - 12,000 6dF galaxies show the redshift-scaling comb, so it is not instrumental.
  - Earlier repo https://github.com/hippke/laserpulses (2017; saved): "I have checked several (7) examples and never found a signal in two independent datasets of the same object". He also found "the same signals" in QSO spectra, which contradicts BT16's "no quasars".
  - [INF: H19 does not test whether the 1.64e-12 s peak is confined to about 1% of F2–K1 stars, so the rarity argument is only partly answered. H19's "R = 4,000" for SDSS is higher than BT16/I18's R ≈ 2000.]
- **TL17 / TL22**: interpretive (axion dark-matter cores), with no new spectral analysis of their own.
  - TL22 claims the two APF stars show a "smooth small wide bump ... just below 1% of the continuum".
  - TL22 claims HIP 62207 and HIP 54677 (from Ma et al. 2023's radio search) "belong to the sample of 236 SDSS stars". [INF: no row in Tables 1–2 is brighter than g = 11.24, and no row lies at HIP 62207's RA (about 191.2°, from memory; SIMBAD was unreachable to verify). The claim looks wrong.]
- **Exo20**: lists TYC 3010-1024-1 as the BT16 exemplar. Its text says "The two brightest of these stars were observed with the APF, but no signs of a spectral comb were found".
- **No reanalysis using LAMOST, Gaia or any other independent survey spectrograph was found** (arXiv API, web search, and the 27 Semantic Scholar citations of BT16, saved as `s2_citations_bt2016.json`).

## 4. Could LAMOST LRS see it?

What the sources say [SRC]:
- B12 p.9–10: "Assuming a spectrograph having a resolution of 0.1 nm, comparable to the resolution of the SDSS, one could observe pulses separated by 10-12 s < τ < 10-15 s". It adds: "for large values of τ and assuming a constant wavelength resolution, the closely spaced peaks are easier to detect at longer wavelengths". [INF: τ = 1.65e-12 s is at or beyond the long end of that range, and SDSS's true resolution is about 0.2–0.4 nm, not 0.1 nm.]
- B10a eq.6: the detectable delay is limited by Δt = λ²/(c δλ). [INF: for R = 1800, Δt ≈ R·λ/c ≈ 3.3e-12 s at 5500 Å, about 2× the claimed τ.]
- BT16 p.26: the period is "only a factor of 6 larger than the sampling resolution", and RV shifts weaken the peak (×1.15 at 150 km/s, ×1.4 at 300 km/s).
- I18: APF frequency resolution 5.74e9 Hz versus the period 6.07e11 Hz, "easily resolving" it.
- H19: ρ_max = R·ρ_min ≈ 4e-12 s for SDSS.

My inference [INF]:
- LAMOST LRS (3690–9100 Å, R ≈ 1800 at 5500 Å; log-λ pixels, 1e-4 dex per LAMOST docs — check COEFF1 in real headers) has nearly the same pixel scale and slightly lower resolution than SDSS (R about 1500–2500).
- A cosine with P_ν = 6.07e11 Hz convolved with a Gaussian LSF at constant R keeps exp(−2π²σ_ν²t²) of its amplitude:
  - R = 2000: about 0.21 at 3700 Å, 0.49 at 5500 Å, 0.77 at 9000 Å.
  - R = 1800: about 0.14, 0.41 and 0.72 at the same wavelengths.
  - So if the modulation is astrophysical and BT16's SDSS amplitude is post-LSF, LAMOST would keep roughly 70–95% of the SDSS amplitude, with most of the information redward of about 5500 Å.
  - In principle it is detectable at similar spectrum S/N. Over 369–910 nm the peak would fall at N ≈ 795, not 765.
- **Key confound**: if H19 is right, the peak comes from stellar line spacings in the spectrum itself. LAMOST spectra of the same F–K stars would then show a peak at a similar t whenever S/N allows. A LAMOST "detection" therefore does not separate the ETI and line-spacing explanations. The informative tests are:
  - same star, both instruments, epoch-matched;
  - whether the peak is star-specific (about 1%) or population-wide in matched F2–K1 control stars;
  - synthetic or template spectra pushed through the identical pipeline.

## 5. Open ambiguities
1. 234 (abstract) vs 228 (tables) vs 236 (TL17) vs 180 (Fig. 22).
2. The period value: 1.6465e-12 s (written "10-13" in §8), 6.127e11 Hz (BT16) vs 6.069e11 Hz (I18); no formal error bar.
3. Smoothing length (2.5%, from B13) and edge handling are not restated in BT16; flux or error weighting, masking, and the treatment of SDSS masked or zero-ivar pixels are not described.
4. Which SDSS spectral product was used (spPlate/spSpec from DR8 vs a later reduction)? Pixel counts of about 3900 suggest DR8 `spec` files; this is not stated.
5. The K5/M5 rows in Table 2 contradict the text.
6. I18 did not degrade APF to R ≈ 2000 or use the SDSS pipeline, which H19 notes could explain the non-detection.
