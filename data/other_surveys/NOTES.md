# Other public spectra for the 228 Borra & Trottier 2016 stars (data availability only)

Run 2026-12-14 (UTC 12-15). Blind: no spectrum was downloaded and no Fourier content was looked at.
Only catalog/fibermap rows were fetched. Outputs: `data/raw/other_surveys/*.csv` (one row per matched
spectrum, with `bt_key` = BT16 plate-mjd-fiber, `sep_arcsec`). Query scripts: `_work/other_surveys_queries/`
(`common.py` = TAP helper and box/cone builder; run with `.venv/bin/python`).

Target need: fixed delay 1.6465e-12 s gives a ripple period Δλ = λ²/(cτ) ≈ 5.06 Å at 5000 Å (≈15 Å at 8600 Å),
so R ≳ 1500 near 5000 Å and a span of many periods.

| Survey | R near 5000 Å | BT16 stars with ≥1 spectrum | spectra | file |
|---|---|---|---|---|
| SDSS DR17 repeats (not BT16's plate-mjd-fiber) | ~1800-2000 | **57** (44 on a different plate, 15 same plate other MJD) | 90 (85 SDSS/SEGUE, 5 BOSS); 89 have snMedian>10; 17 stars have ≥2 extra | `sdss_dr17_specobjall_xmatch2arcsec.csv` (`is_bt16_spectrum`=0) |
| DESI DR1 (iron, healpix coadds) | ~3000-4000 | **27** | 31 (main/backup 16, main/bright 11, sv1/sv3 4); all SPECTYPE=STAR | `desi_dr1_iron_healpix_redrock_xmatch2arcsec.csv` |
| LAMOST MRS DR11 v2.0 (DR10 v2.0: 5 stars/120 rows) | ~7500, but B arm 4950-5350 Å only | **6** (all bright, G 10.8-14.5) | 128 rows (B+R, 1-8 epochs) | `lamost_dr11_v2.0_mrs_med_catalogue_xmatch3arcsec.csv` |
| Gaia DR3 RVS mean spectra | ~11500, 8460-8700 Å only | **≤6** candidates (the only matches with a Gaia DR3 radial_velocity; G 10.8-14.5, same stars as MRS); `has_rvs` NOT yet confirmed | - | `gaia_dr3lite_gavo_xmatch3arcsec.csv` (227/228 have a Gaia source) |
| APOGEE DR17 | IR (H band) | 0 | 0 | `apogee_dr17_apogeestar_xmatch3arcsec.csv` |
| GALAH DR4 | ~28000 | 0 | 0 | `galah_dr4_mainspectable_xmatch3arcsec.csv` |
| RAVE DR6 | ~7500 (CaT) | 0 | 0 | `rave_dr6_obsdata_xmatch3arcsec.csv` |
| Gaia-ESO DR5.1 | 17000-47000 | 0 | 0 | `gaiaeso_dr5_1_eso_xmatch3arcsec.csv` |

SDSS: all 228 BT16 spectra were recovered at their exact plate/mjd/fiber (sanity check passed).

## Services and queries
- SDSS DR17 / APOGEE: SkyServer SqlSearch (GET only; POST errors):
  `https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?cmd=...&format=csv`, batches of 40 stars:
  `SELECT s.* FROM (VALUES (ra,dec),...) t(ra,dec) CROSS APPLY dbo.fGetNearbySpecObjAllEq(t.ra,t.dec,0.05) n JOIN SpecObjAll s ON s.specobjid=n.specobjid`
  (same with `fGetNearbyApogeeStarEq` / apogeeStar), then 2" (3" APOGEE) cut. Slow: ~3 min per batch.
  Download: `https://data.sdss.org/sas/dr17/sdss/spectro/redux/<run2d>/spectra/lite/<PLATE4>/spec-<PLATE4>-<MJD>-<FIBER4>.fits`
  (BOSS: `.../eboss/spectro/redux/v5_13_2/spectra/lite/...`); `run2d` is in the CSV.
- DESI DR1: data.desi.lbl.gov returned 503 and Data Lab TAP/SPARCL API were down (JDBC errors / 404), so used the
  public AWS mirror `https://desidata.s3.amazonaws.com/dr1/...`. Computed nside=64 NESTED healpix per star
  (`hp.py`, own implementation), listed `dr1/spectro/redux/iron/healpix/<survey>/<program>/<hp//100>/<hp>/` for 17
  survey/program combos (208 pixels, 368 with data), read FIBERMAP of each `redrock-*.fits` (0.27 GB streamed,
  not kept), 2" cut on TARGET_RA/DEC. Spectra: `coadd_url` column (per-healpix coadd; same path on the S3 mirror).
  Caveat: a star within 2" of a healpix boundary could be missed (negligible).
- LAMOST MRS: `https://www.lamost.org/dr11/v2.0/voservice/tap/sync` (and dr10/v2.0), table `med_catalogue`,
  box OR-query, 3" cut (TAP ignores FORMAT=csv; returns VOTable). Spectra: by obsid from the DR11 v2.0 site
  (check the DR11 site for the MRS fits URL pattern before downloading).
- Gaia: ESA archive (gea.esac.esa.int) showed a "Temporarily unavailable" page all session; ARI mirror TAP broken.
  Used GAVO `https://dc.g-vo.org/tap` `gaia.dr3lite` (no `has_rvs` column). TODO when ESA is back:
  `_work/other_surveys_queries/gaia_esa.py` (adds has_rvs, grvs_mag) -> `gaia_dr3_xmatch3arcsec_with_has_rvs.csv`.
  RVS mean spectra were published essentially only for G_RVS ≲ 12, so 0-6 stars at most; RVS span (~240 Å) holds ~16 periods.
- GALAH DR4: Data Central TAP `https://datacentral.org.au/vo/tap`, `galah_dr4.mainspectable`.
- RAVE DR6: `https://www.rave-survey.org/tap`, `ravedr6.dr6_obsdata` (ra_input/dec_input).
- Gaia-ESO: ESO catalogue TAP `https://archive.eso.org/tap_cat`, `safcat.GES_DR5_1_V1`.
- VizieR TAP timed out all session (not needed in the end).

## Takeaways (availability only)
- Best independent route: SDSS repeat epochs (57 stars, 44 on different plates = independent fibers/plugging) and
  DESI DR1 (27 stars, different instrument, higher R). Union: 75 distinct BT16 stars (9 in both).
- MRS/RVS/surveys at high R only cover the ~6 brightest BT16 stars (the SEGUE bright plates 3000/3003/3005 and 1167).
