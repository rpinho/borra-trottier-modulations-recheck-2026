#!/usr/bin/env python3
"""A5: SDSS repeat epochs of BT16 stars vs same-plate controls.
usage: sdss_repeats.py build | fetch | run
build -> data/sdss_rep/spectra.csv (role = bt_orig | bt_rep | ctrl, with group = the target spectrum it controls)
fetch -> data/raw/sdss_spec/spec-*.fits (download only)
run   -> results/a5_*.csv, results/a5_summary.json
"""
import io, json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "sdss_rep"); os.makedirs(OUT, exist_ok=True)
URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
K, KMIN = 10, 5


def sql(q):
    for k in range(4):
        try:
            r = requests.get(URL, params=dict(cmd=q, format="csv"), timeout=300)
            if r.ok and r.text.startswith("#Table"):
                return pd.read_csv(io.StringIO(r.text.split("\n", 1)[1]))
        except Exception as e:
            print("retry", e)
        time.sleep(5 * (k + 1))
    raise RuntimeError(q[:100])


def pick_controls(t, plate_stars, bt_pos):
    c = plate_stars[(plate_stars.fiberid != t.fiberid) & (plate_stars.zwarning == 0) & (plate_stars.snMedian > 0)]
    far = np.array([np.min(np.hypot((r.ra - bt_pos[:, 0]) * np.cos(np.radians(r.dec)), r.dec - bt_pos[:, 1])) * 3600 > 3
                    for r in c.itertuples()]) if len(c) else np.array([], bool)
    c = c[far]
    ratio = c.snMedian / t.snMedian
    c = c[(ratio >= 0.67) & (ratio <= 1.5)]
    same = c[c.subclass == t.subclass]
    if len(same) < K and isinstance(t.subclass, str) and len(t.subclass) > 0:
        letter = t.subclass[0]
        same = c[c.subclass.astype(str).str.startswith(letter)]
    same = same.assign(d=np.abs(np.log10(same.snMedian / t.snMedian))).sort_values(["d", "fiberid"]).head(K)
    return same


def build():
    x = pd.read_csv(os.path.join(ROOT, "data/raw/other_surveys/sdss_dr17_specobjall_xmatch2arcsec.csv"))
    x = x[(x["class"] == "STAR") & (x.zwarning == 0)]
    bt_keys = set(x[x.is_bt16_spectrum == 0].bt_key)
    tg = x[x.bt_key.isin(bt_keys)].copy()
    tg["role"] = np.where(tg.is_bt16_spectrum == 1, "bt_orig", "bt_rep")
    bt_pos = x.drop_duplicates("bt_key")[["bt_ra", "bt_dec"]].to_numpy()
    rows = []
    for (p, m), g in tg.groupby(["plate", "mjd"]):
        ps = sql(f"SELECT specobjid,plate,mjd,fiberid,ra,dec,subclass,snMedian,zwarning,run2d FROM SpecObjAll WHERE plate={p} AND mjd={m} AND class='STAR'")
        for t in g.itertuples():
            gid = f"{t.plate:04d}-{t.mjd}-{t.fiberid:04d}"
            rows.append(dict(role=t.role, group=gid, bt_key=t.bt_key, plate=t.plate, mjd=t.mjd, fiberid=t.fiberid,
                             subclass=t.subclass, snMedian=t.snMedian, run2d=t.run2d, instrument=t.instrument))
            cs = pick_controls(t, ps, bt_pos)
            for c in cs.itertuples():
                rows.append(dict(role="ctrl", group=gid, bt_key=t.bt_key, plate=c.plate, mjd=c.mjd, fiberid=c.fiberid,
                                 subclass=c.subclass, snMedian=c.snMedian, run2d=c.run2d, instrument=t.instrument))
        print(p, m, len(g), len(ps), flush=True)
    d = pd.DataFrame(rows)
    d["path"] = [f"data/raw/sdss_spec/spec-{r.plate:04d}-{r.mjd}-{r.fiberid:04d}.fits" for r in d.itertuples()]
    d.to_csv(os.path.join(OUT, "spectra.csv"), index=False)
    print(d.role.value_counts().to_dict(), "stars with repeats:", d[d.role == "bt_rep"].bt_key.nunique())


def fetch():
    import fetch_4_sdss_spec as F
    F.SAS = "https://dr17.sdss.org/sas/dr17"   # same SAS tree, faster mirror
    d = pd.read_csv(os.path.join(OUT, "spectra.csv")).drop_duplicates("path")
    pmf = [(r.plate, r.mjd, r.fiberid) for r in d.itertuples()]
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(F.get, pmf))
    print(pd.Series([r["status"] for r in res]).value_counts().to_dict())


def run():
    import bt_fft as B, primary as P
    d = pd.read_csv(os.path.join(OUT, "spectra.csv"))
    snr = {}
    for p in d.path.unique():
        try:
            snr[p] = B.window_snr(*B.read_any(os.path.join(ROOT, p)))["snr_window"]
        except Exception:
            snr[p] = np.nan
    d["snr_window"] = d.path.map(snr)
    d.to_csv(os.path.join(ROOT, "results/a5_spectra_snr.csv"), index=False)
    out = {}

    def rows_for(role, best=True, sel=None):
        t = d[d.role == role].dropna(subset=["snr_window"])
        if sel is not None:
            t = t[sel(t)]
        if best:
            t = t.sort_values(["bt_key", "snMedian"], ascending=[True, False]).groupby("bt_key").head(1)
        rows = []
        for r in t.itertuples():
            cs = d[(d.role == "ctrl") & (d.group == r.group)].snr_window.dropna().to_numpy()
            if len(cs) >= KMIN:
                rows.append((r.bt_key, r.group, r.snr_window, cs))
        return rows

    def summ(rows, label):
        if not rows:
            return {"label": label, "n_stars": 0}
        mean_r, p = P.perm_test(rows)
        _, p_lo = P.perm_test([(a, b, -x, -cs) for a, b, x, cs in rows])
        x = np.array([v for _, _, v, _ in rows]); c = np.concatenate([cs for *_, cs in rows])
        return {"label": label, "n_stars": len(rows), "n_controls": int(len(c)), "mean_r": round(mean_r, 4), "p_upper": p,
                "p_lower": p_lo, "median_snr_bt": round(float(np.median(x)), 3), "median_snr_ctrl": round(float(np.median(c)), 3),
                "bt_gt5": int((x > 5).sum()), "bt_gt5.5": int((x > 5.5).sum()), "ctrl_gt5": int((c > 5).sum()), "ctrl_gt5.5": int((c > 5.5).sum())}

    orig_plate = {k: g for k, g in d[d.role == "bt_orig"].groupby("bt_key").plate.first().items()}
    out["A5_primary_repeats"] = summ(rows_for("bt_rep"), "repeats, best snMedian per star")
    out["originals"] = summ(rows_for("bt_orig"), "BT16 original spectra (selection baseline)")
    out["repeats_other_plate"] = summ(rows_for("bt_rep", sel=lambda t: t.plate != t.bt_key.map(orig_plate)), "repeats on a different plate")
    out["repeats_same_plate"] = summ(rows_for("bt_rep", sel=lambda t: t.plate == t.bt_key.map(orig_plate)), "repeats on the same plate, other MJD")
    out["repeats_all_spectra_upper_only"] = summ(rows_for("bt_rep", best=False), "all repeat spectra (not independent within star)")
    o = d[d.role == "bt_orig"].set_index("bt_key").snr_window
    rr = d[d.role == "bt_rep"].sort_values(["bt_key", "snMedian"], ascending=[True, False]).groupby("bt_key").head(1).set_index("bt_key").snr_window
    j = pd.concat([o.rename("orig"), rr.rename("rep")], axis=1).dropna()
    from scipy import stats
    out["paired_orig_vs_repeat"] = {"n": len(j), "median_orig": round(float(j.orig.median()), 3), "median_rep": round(float(j.rep.median()), 3),
                                    "wilcoxon_p_two_sided": float(stats.wilcoxon(j.orig, j.rep).pvalue), "spearman": float(stats.spearmanr(j.orig, j.rep)[0])}
    out["decision_A5_p_lt_0.01"] = bool(out["A5_primary_repeats"].get("p_upper", 1) < 0.01)
    json.dump(out, open(os.path.join(ROOT, "results/a5_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    {"build": build, "fetch": fetch, "run": run}[sys.argv[1]]()
