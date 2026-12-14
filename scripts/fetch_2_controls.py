"""Step 2: matched LAMOST DR10 controls per FREEZE.md (Data, 'Matched controls').
For each BT16 star with a LAMOST match, take its highest-snrg spectrum's LASP parameters (T, G, F, S) and find
stellar-table spectra with |teff-T|<=300, |logg-G|<=0.5, |feh-F|<=0.5, 0.67 <= snrg/S <= 1.5, ranked by
d = sqrt(((teff-T)/100)^2 + ((logg-G)/0.2)^2 + ((feh-F)/0.2)^2 + ((log10 snrg - log10 S)/0.1)^2), ties by obsid.
Excluded: any spectrum within 3 arcsec of any of the 228 BT16 positions. One spectrum per distinct star
(gaia_source_id, else 3 arcsec position), keeping the nearest. Keep K=50.
Outputs data/controls_matched.csv and data/raw/controls_candidates.csv (all fetched candidates)."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from fetch_common import DATA, tap_query, load_bt, sep_arcsec

K = 50
COLS = ("obsid, gp_id, lmjd, planid, spid, fiberid, ra, dec, teff, teff_err, logg, logg_err, feh, feh_err, "
        "subclass, snrg, snrr, snri, gaia_source_id")


def query(T, G, F, S, top):
    d2 = (f"POWER((teff-({T}))/100,2)+POWER((logg-({G}))/0.2,2)+POWER((feh-({F}))/0.2,2)"
          f"+POWER((LOG10(snrg)-LOG10({S}))/0.1,2)")
    return (f"SELECT TOP {top} {COLS}, {d2} AS d2 FROM stellar WHERE teff BETWEEN {T-300} AND {T+300} "
            f"AND logg BETWEEN {G-0.5} AND {G+0.5} AND feh BETWEEN {F-0.5} AND {F+0.5} "
            f"AND snrg BETWEEN {0.67*S} AND {1.5*S} ORDER BY d2 ASC, obsid ASC")


def select(c, T, G, F, S, bt_pos):
    c = c.copy()
    c["distance"] = np.sqrt(((c.teff - T) / 100) ** 2 + ((c.logg - G) / 0.2) ** 2 + ((c.feh - F) / 0.2) ** 2
                            + ((np.log10(c.snrg) - np.log10(S)) / 0.1) ** 2)
    c = c.sort_values(["distance", "obsid"], kind="mergesort").reset_index(drop=True)
    # exclude anything within 3" of any BT16 star
    mind = np.array([sep_arcsec(r, d, bt_pos[:, 0], bt_pos[:, 1]).min() for r, d in zip(c.ra, c.dec)]) \
        if len(c) else np.array([])
    c = c[mind > 3.0]
    keep, gaia_seen, pos = [], set(), []
    for i, r in c.iterrows():
        g = str(r.gaia_source_id).strip() if r.gaia_source_id is not None else ""
        if g in ("", "0", "-1", "nan", "None", "--"):
            g = ""
        if g and g in gaia_seen:
            continue
        if pos and np.min(sep_arcsec(r.ra, r.dec, np.array([p[0] for p in pos]), np.array([p[1] for p in pos]))) <= 3.0:
            continue
        keep.append(i)
        pos.append((r.ra, r.dec))
        if g:
            gaia_seen.add(g)
        if len(keep) == K:
            break
    return c.loc[keep]


def one(args):
    row, bt_pos = args
    T, G, F, S = float(row.teff), float(row.logg), float(row.feh), float(row.snrg)
    top = 400
    while True:
        cand = tap_query(query(T, G, F, S, top), tag=f"controls {row.bt_key} top{top}")
        sel = select(cand, T, G, F, S, bt_pos)
        if len(sel) >= K or len(cand) < top or top >= 6400:
            break
        top *= 4
    cand.insert(0, "bt_key", row.bt_key)
    sel = sel.copy()
    sel.insert(0, "bt_key", row.bt_key)
    sel.insert(1, "rank", np.arange(1, len(sel) + 1))
    sel["n_candidates_fetched"] = len(cand)
    print(f"{row.bt_key}: {len(sel)} controls (fetched {len(cand)})", flush=True)
    return cand, sel


def main():
    bt = load_bt()
    bt_pos = bt[["ra_deg", "dec_deg"]].to_numpy()
    m = pd.read_csv(DATA / "bt_lamost_match.csv")
    best = m[m.is_best_snrg].dropna(subset=["teff", "logg", "feh", "snrg"])
    best = best[best.snrg > 0]
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(one, [(r, bt_pos) for r in best.itertuples()]))
    cands = pd.concat([r[0] for r in res], ignore_index=True)
    cands.to_csv(DATA / "raw/controls_candidates.csv", index=False)
    sel = pd.concat([r[1] for r in res], ignore_index=True)
    ref = best[["bt_key", "obsid", "teff", "logg", "feh", "snrg"]].rename(
        columns=lambda c: c if c == "bt_key" else f"bt_{c}")
    sel = sel.merge(ref, on="bt_key").drop(columns=["d2"])
    sel.to_csv(DATA / "controls_matched.csv", index=False)
    n = sel.groupby("bt_key").size().reindex(best.bt_key, fill_value=0)
    print(f"BT stars with params {len(best)}; controls rows {len(sel)}; distinct control obsids {sel.obsid.nunique()}; "
          f"stars with <20 controls {(n < 20).sum()}; with <50 {(n < 50).sum()}; best snrg<10 {(best.snrg < 10).sum()}")


if __name__ == "__main__":
    main()
