"""Step 1: cone-match the 228 BT16 stars (Tables 1-2) to LAMOST DR10 v2.0 LRS stellar table within 3 arcsec.
Outputs data/bt_lamost_match.csv (one row per LAMOST spectrum) and data/bt_no_lamost.csv.
Unmatched stars are additionally checked against the general LRS catalogue (any class) for the report."""
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from fetch_common import DATA, tap_query, load_bt, sep_arcsec

COLS = ("obsid, gp_id, uid, designation, lmjd, mjd, planid, spid, fiberid, ra, dec, ra_obs, dec_obs, "
        "teff, teff_err, logg, logg_err, feh, feh_err, rv, rv_err, class, subclass, "
        "snru, snrg, snrr, snri, snrz, gaia_source_id, gaia_g_mean_mag, fibertype")
R = 3.0 / 3600


def cone(row, table="stellar", cols=COLS):
    q = (f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec), "
         f"CIRCLE('ICRS',{row.ra_deg:.6f},{row.dec_deg:.6f},{R:.7f}))")
    df = tap_query(q, tag=f"cone {table} {row.bt_key}")
    df.insert(0, "bt_key", row.bt_key)
    return df


def main():
    bt = load_bt()
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(cone, bt.itertuples()))
    m = pd.concat([r for r in res if len(r)], ignore_index=True)
    m = m.merge(bt[["bt_key", "table", "plate", "fiber", "mjd", "ra_deg", "dec_deg", "sptype", "g_mag", "fft_snr"]]
                .rename(columns={"mjd": "bt_mjd", "table": "bt_table", "sptype": "bt_sptype"}), on="bt_key")
    m["sep_arcsec"] = sep_arcsec(m.ra_deg, m.dec_deg, m.ra, m.dec)
    m = m.sort_values(["bt_key", "snrg", "obsid"], ascending=[True, False, True])
    m["is_best_snrg"] = ~m.duplicated("bt_key")
    m.to_csv(DATA / "bt_lamost_match.csv", index=False)
    nomatch = bt[~bt.bt_key.isin(m.bt_key)].copy()
    # catalogue-only check (spectrum exists but no LASP parameters)
    with ThreadPoolExecutor(4) as ex:
        cat = list(ex.map(lambda r: cone(r, "catalogue", "obsid, class, subclass, snrg, ra, dec"),
                          nomatch.itertuples()))
    ncat = {c.bt_key.iloc[0]: len(c) for c in cat if len(c)}
    nomatch["n_lrs_catalogue_spectra_no_params"] = nomatch.bt_key.map(ncat).fillna(0).astype(int)
    nomatch.to_csv(DATA / "bt_no_lamost.csv", index=False)
    print(f"BT stars {len(bt)}; matched {m.bt_key.nunique()}; spectra {len(m)}; unmatched {len(nomatch)} "
          f"(of which {sum(v > 0 for v in ncat.values())} have catalogue-only spectra)")


if __name__ == "__main__":
    main()
