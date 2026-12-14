"""Step 4b: metadata-only sanity check of SDSS files. Reads PLUG_RA/PLUG_DEC from HDU2 (SPECOBJ legacy, SPALL BOSS) (no flux read)
and the separation from the reference position: BT16 table position for BT files, LAMOST position for controls.
Adds sdss_file, sdss_sep_arcsec and sdss_pos_ok (sep <= 3") to data/controls_sdss.csv; writes
data/raw/sdss_bt_poscheck.csv."""
import pandas as pd
from astropy.io import fits
from fetch_common import DATA, load_bt, sep_arcsec

D = DATA / "raw/sdss_spec"


def plug(name):
    try:
        with fits.open(D / name, memmap=False) as h:
            r = h[2].data[0]  # SPECOBJ (legacy) or SPALL (BOSS)
            return float(r["PLUG_RA"]), float(r["PLUG_DEC"])
    except Exception:  # noqa: BLE001
        return float("nan"), float("nan")


bt = load_bt()
bt["sdss_file"] = [f"spec-{p:04d}-{m}-{f:04d}.fits" for p, m, f in zip(bt.plate, bt.mjd, bt.fiber)]
pr = [plug(n) for n in bt.sdss_file]
bt["sep"] = sep_arcsec(bt.ra_deg, bt.dec_deg, [p[0] for p in pr], [p[1] for p in pr])
bt[["bt_key", "sdss_file", "sep"]].to_csv(DATA / "raw/sdss_bt_poscheck.csv", index=False)
c = pd.read_csv(DATA / "controls_sdss.csv")
ctrl = pd.read_csv(DATA / "controls_matched.csv")[["obsid", "ra", "dec"]].drop_duplicates("obsid")
c = c.drop(columns=[x for x in ("sdss_file", "sdss_sep_arcsec", "sdss_pos_ok", "ra", "dec") if x in c]).merge(ctrl, on="obsid")
c["sdss_file"] = [f"spec-{p:04d}-{m}-{f:04d}.fits" for p, m, f in zip(c.sdss_plate, c.sdss_mjd, c.sdss_fiber)]
pr = [plug(n) for n in c.sdss_file]
c["sdss_sep_arcsec"] = sep_arcsec(c.ra, c.dec, [p[0] for p in pr], [p[1] for p in pr])
c["sdss_pos_ok"] = c.sdss_sep_arcsec <= 3.0
c.to_csv(DATA / "controls_sdss.csv", index=False)
print("BT SDSS sep>1.5\":", int((bt.sep > 1.5).sum()), "nan:", int(bt.sep.isna().sum()), "max", round(bt.sep.max(), 2))
print("controls rows", len(c), "pos_ok", int(c.sdss_pos_ok.sum()), "distinct ok obsids", c[c.sdss_pos_ok].obsid.nunique(),
      "BT stars with >=1 ok SDSS control", c[c.sdss_pos_ok].bt_key.nunique())
