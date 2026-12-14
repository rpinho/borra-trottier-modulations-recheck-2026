#!/usr/bin/env python
"""C5 population control: build the three LAMOST DR10 v2.0 LRS samples and download their spectra.

Data fetch only. No Fourier transform or statistic is computed on any spectrum; downloaded files are
only opened to check they are valid FITS with a COADD table holding FLUX.

Stages (run in order; each is resumable / cached):
  python scripts/fetch_population.py select     # TAP queries -> data/population_sample.csv
  python scripts/fetch_population.py download   # FITS -> data/raw/lamost_spec/<obsid>.fits.gz
  python scripts/fetch_population.py report     # -> _work/FETCH_POPULATION_REPORT.md

Selection (reproducible):
  1. Star-level pseudo-random pre-selection on the LAMOST star group id: MOD(gp_id, P) = 13, done
     server-side in ADQL. gp_id is the integer LAMOST group (star) id, so every spectrum of a selected
     star is returned and a star's chance of selection does not depend on how often it was observed.
  2. Spectrum-level cuts (subclass list, logg > 4.0, snrg > 30) as in FREEZE.md C5.
  3. One spectrum per star: the passing spectrum with the highest snrg (ties: lowest obsid).
  4. Drop stars within 3 arcsec of any of the 228 Borra & Trottier (2016) stars.
  4b. Positional dedupe within each sample (3", keep highest snrg): gp_id falls back to an obsid-like id
      when a spectrum has no Gaia match, so the same star can carry two gp_ids.
  5. Drop stars that land in more than one sample, by gp_id or 3" position (kept in none; logged).
  6. Sort by gp_id, then numpy.random.default_rng(1213).choice(n, N, replace=False).
"""
import argparse
import concurrent.futures as cf
import csv
import gzip
import io
import logging
import os
import random
import sys
import threading
import time
from pathlib import Path

import numpy as np
import requests

LANE = Path(__file__).resolve().parents[1]
TAP = "https://www.lamost.org/dr10/v2.0/voservice/tap/sync"
SPEC_URL = "https://www.lamost.org/dr10/v2.0/spectrum/fits/{obsid}"
TAP_DIR = LANE / "data/raw/population_tap"
SPEC_DIR = LANE / "data/raw/lamost_spec"
SAMPLE_CSV = LANE / "data/population_sample.csv"
PRIOR = LANE / "data/raw/prior_art/pasp_128_114201_tables1_2_combined.csv"
LOG = LANE / "_work/fetch_population.log"
FAIL_CSV = LANE / "_work/fetch_population_failures.csv"
REPORT = LANE / "_work/FETCH_POPULATION_REPORT.md"

SEED = 1213
RESIDUE = 13
EXCL_ARCSEC = 3.0
COLS = "obsid, gp_id, gaia_source_id, ra, dec, subclass, teff, logg, feh, snrg, snrr"

def _in(xs):
    return "(" + ",".join(f"'{x}'" for x in xs) + ")"

SAMPLES = [
    # label, N, modulus P, WHERE cuts
    ("F2-K1", 20000, 61,
     f"subclass IN {_in([f'F{i}' for i in range(2, 10)] + [f'G{i}' for i in range(10)] + ['K0', 'K1'])}"
     " AND logg > 4.0 AND snrg > 30"),
    ("A", 2000, 37, f"subclass IN {_in([f'A{i}' for i in range(10)])} AND logg > 4.0 AND snrg > 30"),
    ("K5-K7", 2000, 37, f"subclass IN {_in(['K5', 'K6', 'K7'])} AND logg > 4.0 AND snrg > 30"),
]

log = logging.getLogger("fetch_population")

def setup_logging():
    LOG.parent.mkdir(parents=True, exist_ok=True)
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    for h in (logging.FileHandler(LOG), logging.StreamHandler(sys.stdout)):
        h.setFormatter(fmt)
        log.addHandler(h)
    log.setLevel(logging.INFO)

# ---------------------------------------------------------------- select

def tap_query(adql, out_path, tries=4):
    if out_path.exists() and out_path.stat().st_size > 1000:
        log.info("cached TAP result %s", out_path.name)
        return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    for k in range(tries):
        try:
            t0 = time.time()
            r = requests.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql},
                              timeout=1800, stream=True)
            r.raise_for_status()
            tmp = out_path.with_suffix(".part")
            with open(tmp, "wb") as f:
                for chunk in r.iter_content(1 << 16):
                    f.write(chunk)
            head = tmp.read_bytes()[:4000].decode("utf-8", "replace")
            if 'QUERY_STATUS" value="OK"' not in head:
                raise RuntimeError("TAP status not OK: " + head[-600:])
            os.replace(tmp, out_path)
            log.info("TAP %s in %.0f s (%d B)", out_path.name, time.time() - t0, out_path.stat().st_size)
            return out_path
        except Exception as e:  # noqa: BLE001
            log.warning("TAP try %d failed: %s", k + 1, e)
            time.sleep(30 * (k + 1))
    raise RuntimeError(f"TAP query failed: {adql}")

def read_vot(path):
    from astropy.io.votable import parse_single_table
    t = parse_single_table(str(path)).to_table()
    out = {}
    for c in t.colnames:
        col = t[c]
        out[c] = np.asarray(col.filled() if hasattr(col, "filled") else col)
    return out

def sep_arcsec_min(ra, dec, ra0, dec0):
    """Minimum angular separation (arcsec) of each (ra,dec) to the set (ra0,dec0)."""
    r, d = np.radians(ra)[:, None], np.radians(dec)[:, None]
    r0, d0 = np.radians(ra0)[None, :], np.radians(dec0)[None, :]
    best = np.full(len(ra), np.inf)
    for i in range(0, len(ra), 2000):  # chunk to keep memory small
        s = slice(i, i + 2000)
        a = np.sin((d[s] - d0) / 2) ** 2 + np.cos(d[s]) * np.cos(d0) * np.sin((r[s] - r0) / 2) ** 2
        best[s] = np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))).min(axis=1) * 3600
    return best

def close_pairs(ra, dec, arcsec=EXCL_ARCSEC):
    """Index pairs (i<j) closer than arcsec, via astropy search_around_sky."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg)
    a, b, _, _ = c.search_around_sky(c, arcsec * u.arcsec)
    m = a < b
    pr = sorted(zip(a[m].tolist(), b[m].tolist()))
    return pr

def select():
    prior = list(csv.DictReader(open(PRIOR)))
    pra = np.array([float(p["ra_deg"]) for p in prior])
    pdec = np.array([float(p["dec_deg"]) for p in prior])
    log.info("prior-art stars for exclusion: %d", len(pra))
    per = {}
    for label, n, P, cuts in SAMPLES:
        adql = f"SELECT {COLS} FROM stellar WHERE {cuts} AND MOD(gp_id, {P}) = {RESIDUE}"
        log.info("[%s] ADQL: %s", label, adql)
        (TAP_DIR / f"{label}.adql").parent.mkdir(parents=True, exist_ok=True)
        (TAP_DIR / f"{label}.adql").write_text(adql + "\n")
        t = read_vot(tap_query(adql, TAP_DIR / f"{label}.vot.xml"))
        nspec = len(t["obsid"])
        # one spectrum per star: highest snrg, ties lowest obsid
        order = np.lexsort((t["obsid"], -t["snrg"].astype(float), t["gp_id"]))
        gp = t["gp_id"][order]
        first = np.ones(len(gp), bool)
        first[1:] = gp[1:] != gp[:-1]
        keep = order[first]
        t = {k: v[keep] for k, v in t.items()}
        nstar = len(t["obsid"])
        d = sep_arcsec_min(t["ra"].astype(float), t["dec"].astype(float), pra, pdec)
        ok = d > EXCL_ARCSEC
        t = {k: v[ok] for k, v in t.items()}
        # positional dedupe: gp_id is the Gaia id when LAMOST has one, else obsid-based, so one star
        # can carry two gp_ids. Greedy by snrg (desc, then obsid): drop anything within 3" of a kept star.
        o = np.lexsort((t["obsid"], -t["snrg"].astype(float)))
        t = {k: v[o] for k, v in t.items()}
        pairs = close_pairs(t["ra"].astype(float), t["dec"].astype(float))
        drop = np.zeros(len(t["obsid"]), bool)
        for i, j in pairs:  # i < j, so i has higher snrg
            if not drop[i]:
                drop[j] = True
        t = {k: v[~drop] for k, v in t.items()}
        log.info("[%s] %d spectra, %d distinct gp_id, %d excluded (<3\" prior art), %d positional duplicates, %d left",
                 label, nspec, nstar, int((~ok).sum()), int(drop.sum()), len(t["obsid"]))
        per[label] = t
    # cross-sample duplicates
    seen = {}
    for label, t in per.items():
        for g in t["gp_id"]:
            seen[int(g)] = seen.get(int(g), 0) + 1
    dup = {g for g, c in seen.items() if c > 1}
    labs = list(per)
    ra = np.concatenate([per[l]["ra"].astype(float) for l in labs])
    de = np.concatenate([per[l]["dec"].astype(float) for l in labs])
    lab = np.concatenate([[l] * len(per[l]["ra"]) for l in labs])
    gpa = np.concatenate([per[l]["gp_id"] for l in labs])
    for i, j in close_pairs(ra, de):
        if lab[i] != lab[j]:
            dup.update({int(gpa[i]), int(gpa[j])})
    log.info("stars in more than one sample by gp_id or 3\" position (dropped from all): %d", len(dup))
    rows = []
    rng = np.random.default_rng(SEED)
    for label, n, P, cuts in SAMPLES:
        t = per[label]
        m = np.array([int(g) not in dup for g in t["gp_id"]], bool)
        t = {k: v[m] for k, v in t.items()}
        o = np.argsort(t["gp_id"], kind="stable")
        t = {k: v[o] for k, v in t.items()}
        if len(t["obsid"]) < n:
            raise RuntimeError(f"[{label}] only {len(t['obsid'])} candidates for N={n}; lower P")
        pick = np.sort(rng.choice(len(t["obsid"]), n, replace=False))
        log.info("[%s] sampled %d of %d candidates (seed %d)", label, n, len(t["obsid"]), SEED)
        for i in pick:
            rows.append({"obsid": int(t["obsid"][i]), "gp_id": int(t["gp_id"][i]),
                         "gaia_source_id": str(t["gaia_source_id"][i]).strip(),
                         "ra": float(t["ra"][i]), "dec": float(t["dec"][i]),
                         "subclass": str(t["subclass"][i]).strip(),
                         "teff": float(t["teff"][i]), "logg": float(t["logg"][i]),
                         "feh": float(t["feh"][i]), "snrg": float(t["snrg"][i]),
                         "snrr": float(t["snrr"][i]), "sample": label})
    SAMPLE_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(SAMPLE_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %s (%d rows)", SAMPLE_CSV, len(rows))

# ---------------------------------------------------------------- download

_fail_lock = threading.Lock()
_count_lock = threading.Lock()
_counts = {"ok": 0, "skip": 0, "fail": 0, "bytes": 0}

def verify_fits(data: bytes):
    """Check the bytes are a gzip FITS whose HDU1 has a FLUX column. No statistics computed."""
    from astropy.io import fits
    raw = gzip.decompress(data)
    with fits.open(io.BytesIO(raw)) as h:
        if len(h) < 2 or "FLUX" not in [c.upper() for c in h[1].columns.names]:
            raise ValueError("no FLUX column in HDU1")

def fetch_one(obsid, session, tries=6):
    dst = SPEC_DIR / f"{obsid}.fits.gz"
    if dst.exists() and dst.stat().st_size > 0:
        return "skip", dst.stat().st_size, ""
    err = ""
    for k in range(tries):
        try:
            r = session.get(SPEC_URL.format(obsid=obsid), timeout=120)
            r.raise_for_status()
            data = r.content
            if data[:2] != b"\x1f\x8b":
                raise ValueError(f"not gzip (first bytes {data[:40]!r})")
            verify_fits(data)
            if dst.exists() and dst.stat().st_size > 0:  # another fetcher won the race
                return "skip", dst.stat().st_size, ""
            tmp = SPEC_DIR / f".{obsid}.fits.gz.part{os.getpid()}_{threading.get_ident()}"
            with open(tmp, "wb") as f:
                f.write(data)
            os.replace(tmp, dst)
            return "ok", len(data), ""
        except Exception as e:  # noqa: BLE001
            err = f"{type(e).__name__}: {e}"[:300]
            time.sleep(min(300, 5 * 2 ** k) * (0.5 + random.random()))
    return "fail", 0, err

def download(workers):
    SPEC_DIR.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(SAMPLE_CSV)))
    obsids = [int(r["obsid"]) for r in rows]
    todo = [o for o in obsids if not (SPEC_DIR / f"{o}.fits.gz").exists()]
    log.info("download: %d in sample, %d already present, %d to fetch, %d workers",
             len(obsids), len(obsids) - len(todo), len(todo), workers)
    new_fail = not FAIL_CSV.exists()
    ff = open(FAIL_CSV, "a", newline="")
    fw = csv.writer(ff)
    if new_fail:
        fw.writerow(["time", "obsid", "error"])
    t0 = time.time()
    local = threading.local()

    def task(o):
        if not hasattr(local, "s"):
            local.s = requests.Session()
            local.s.headers["User-Agent"] = "lamost-population-fetch/1.0"
        return o, fetch_one(o, local.s)

    done = 0
    with cf.ThreadPoolExecutor(workers) as ex:
        for o, (status, nbytes, err) in ex.map(task, todo):
            done += 1
            _counts[status] += 1
            _counts["bytes"] += nbytes
            if status == "fail":
                log.warning("FAIL %s %s", o, err)
                fw.writerow([time.strftime("%Y-%m-%dT%H:%M:%S"), o, err])
                ff.flush()
            if done % 100 == 0 or done == len(todo):
                el = time.time() - t0
                log.info("progress %d/%d ok=%d skip=%d fail=%d %.1f MB %.2f files/s eta %.1f h",
                         done, len(todo), _counts["ok"], _counts["skip"], _counts["fail"],
                         _counts["bytes"] / 1e6, done / el, (len(todo) - done) / max(done / el, 1e-9) / 3600)
    ff.close()
    log.info("download pass finished: %s", _counts)

# ---------------------------------------------------------------- report

def report():
    rows = list(csv.DictReader(open(SAMPLE_CSV)))
    failed = set()
    if FAIL_CSV.exists():
        failed = {r["obsid"] for r in csv.DictReader(open(FAIL_CSV))}
    lines = ["# C5 population fetch report", "",
             f"Generated {time.strftime('%Y-%m-%d %H:%M %Z')} by scripts/fetch_population.py report.", "",
             "Selection: LAMOST DR10 v2.0 LRS `stellar` table via TAP; star pre-selection MOD(gp_id, P) = 13 "
             "(P = 61 for F2-K1, 37 for A and K5-K7); cuts logg > 4.0 and snrg > 30 for all three samples "
             "(A stars do have LASP logg in DR10, so the cut was applied to them too); one spectrum per star "
             "(highest snrg); one star per 3\" (gp_id lacks a Gaia id for some spectra); stars within 3\" of the "
             "228 BT16 stars removed; stars in >1 sample removed; "
             "final draw numpy default_rng(1213). ADQL and raw VOTables: data/raw/population_tap/.", "",
             "Caveat: gp_id is the Gaia DR3 id when the spectrum has one, otherwise an obsid-like id, so a star "
             "with both kinds of spectra has two chances at the MOD pre-selection (about 6% of selected rows "
             "have no Gaia id). The 3\" positional dedupe removes the resulting duplicates (1 in F2-K1).", "",
             "| sample | N | downloaded (file present) | missing | logged failures | bytes |",
             "|---|---|---|---|---|---|"]
    tot = [0, 0, 0, 0, 0]
    for label, n, P, cuts in SAMPLES:
        sub = [r for r in rows if r["sample"] == label]
        present = [r for r in sub if (SPEC_DIR / f"{r['obsid']}.fits.gz").exists()]
        nb = sum((SPEC_DIR / f"{r['obsid']}.fits.gz").stat().st_size for r in present)
        nf = sum(1 for r in sub if r["obsid"] in failed and not (SPEC_DIR / f"{r['obsid']}.fits.gz").exists())
        vals = [len(sub), len(present), len(sub) - len(present), nf, nb]
        tot = [a + b for a, b in zip(tot, vals)]
        lines.append(f"| {label} | {vals[0]} | {vals[1]} | {vals[2]} | {vals[3]} | {vals[4]:,} |")
    lines.append(f"| total | {tot[0]} | {tot[1]} | {tot[2]} | {tot[3]} | {tot[4]:,} |")
    lines += ["", "Every downloaded file was checked to be gzip FITS with a FLUX column in HDU1 before it "
              "was renamed into place. No spectrum statistic was computed.",
              "Failures (if any): _work/fetch_population_failures.csv (an obsid can appear there and later "
              "succeed on a resume). Log: _work/fetch_population.log.", "",
              "Resume: `cd " + str(LANE) + " && nohup .venv/bin/python scripts/fetch_population.py download "
              ">> _work/fetch_population.nohup 2>&1 &`"]
    REPORT.write_text("\n".join(lines) + "\n")
    log.info("wrote %s", REPORT)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["select", "download", "report", "all"])
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    setup_logging()
    if a.stage in ("select", "all"):
        select()
    if a.stage in ("download", "all"):
        download(a.workers)
    if a.stage in ("report", "all"):
        report()

if __name__ == "__main__":
    main()
