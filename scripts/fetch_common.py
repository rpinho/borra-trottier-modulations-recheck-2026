"""Shared helpers for the fetch_* scripts (data download only; no spectral analysis)."""
import io
import time
import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
WORK = ROOT / "_work"
TAP = "https://www.lamost.org/dr10/v2.0/voservice/tap/sync"
LAMOST_SPEC = "https://www.lamost.org/dr10/v2.0/spectrum/fits/{obsid}"
FAILLOG = WORK / "fetch_http_failures.log"
UA = {"User-Agent": "open-science-fetch/1.0 (python-requests)"}


def log_failure(kind, target, msg):
    WORK.mkdir(exist_ok=True)
    with open(FAILLOG, "a") as f:
        f.write(f"{dt.datetime.utcnow().isoformat()}Z\t{kind}\t{target}\t{str(msg)[:300]}\n")


def tap_query(query, timeout=900, retries=4, tag=""):
    """Run an ADQL query on LAMOST DR10 v2.0 TAP; return a DataFrame (all columns as returned)."""
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": query}
    last = None
    for attempt in range(retries):
        try:
            r = requests.post(TAP, data=data, timeout=timeout, headers=UA)
            r.raise_for_status()
            if b'QUERY_STATUS" value="ERROR"' in r.content:
                raise RuntimeError("TAP ERROR: " + r.text[:400])
            t = parse_single_table(io.BytesIO(r.content)).to_table()
            df = t.to_pandas()
            for c in df.columns:
                if df[c].dtype == object:
                    df[c] = df[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v)
            return df
        except Exception as e:  # noqa: BLE001
            last = e
            log_failure("TAP", tag or query[:120], f"attempt {attempt+1}: {e}")
            time.sleep(5 * 2 ** attempt)
    raise RuntimeError(f"TAP failed after {retries} attempts: {last}")


def bt_key(row):
    return f"{int(row['plate']):04d}-{int(row['mjd'])}-{int(row['fiber']):04d}"


def load_bt():
    bt = pd.read_csv(DATA / "raw/prior_art/pasp_128_114201_tables1_2_combined.csv")
    bt["bt_key"] = bt.apply(bt_key, axis=1)
    return bt


def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600
