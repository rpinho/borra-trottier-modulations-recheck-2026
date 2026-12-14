#!/usr/bin/env python3
"""A4: fetch DESI DR1 spectra (BT16 stars + candidate controls) from SPARCL. Network only; no window statistic here.
usage: desi_fetch.py meta | spectra
meta    -> data/desi/bt_meta.csv, data/desi/cand_meta.csv
spectra -> data/desi/spec/<sparcl_id>.npz (wavelength, flux, ivar, mask)
"""
import os, sys, time
import numpy as np, pandas as pd
from sparcl.client import SparclClient
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "desi"); SPEC = os.path.join(OUT, "spec"); os.makedirs(SPEC, exist_ok=True)
F = ["sparcl_id", "targetid", "ra", "dec", "spectype", "subtype", "program", "survey", "redshift", "specprimary"]
N_CAND = 120
c = SparclClient()


def meta():
    x = pd.read_csv(os.path.join(ROOT, "data/raw/other_surveys/desi_dr1_iron_healpix_redrock_xmatch2arcsec.csv"))
    tids = sorted({int(t) for t in x.targetid})
    r = c.find(outfields=F, constraints={"targetid": tids, "data_release": ["DESI-DR1"], "specprimary": [True]}, limit=1000)
    bt = pd.DataFrame(r.records)[F].merge(x[["bt_key", "targetid"]].drop_duplicates(), on="targetid")
    bt = bt.drop_duplicates("bt_key"); bt.to_csv(os.path.join(OUT, "bt_meta.csv"), index=False)
    print(len(bt), "BT16 stars with DESI specprimary"); print(bt[["bt_key", "spectype", "subtype", "program"]].to_string())
    rows = []
    for b in bt.itertuples():
        dd = 5.0; da = min(dd / max(np.cos(np.radians(b.dec)), 0.05), 180)
        cons = {"data_release": ["DESI-DR1"], "spectype": ["STAR"], "dec": [b.dec - dd, b.dec + dd], "ra": [max(b.ra - da, 0), min(b.ra + da, 360)]}
        d = pd.DataFrame()
        for k in range(4):
            try:
                r = c.find(outfields=F, constraints=cons, limit=100000); d = pd.DataFrame(r.records); break
            except Exception as e:
                print("retry", e); time.sleep(10)
        if len(d):
            d = d[(d.subtype == b.subtype) & (d.program == b.program) & (d.specprimary == True)]
        if len(d) == 0:
            continue
        d = d[~d.targetid.isin(bt.targetid)]
        sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(b.dec)) * np.sin(np.radians(d.dec)) + np.cos(np.radians(b.dec)) * np.cos(np.radians(d.dec)) * np.cos(np.radians(d.ra - b.ra)), -1, 1)))
        d = d.assign(sep_deg=sep)[sep <= 5.0]
        d = d[np.abs(d.redshift - b.redshift) * 299792.458 < 150].sort_values(["sep_deg", "targetid"]).head(N_CAND)
        d["bt_key"] = b.bt_key; rows.append(d)
        print(b.bt_key, b.subtype, len(d))
    pd.concat(rows).to_csv(os.path.join(OUT, "cand_meta.csv"), index=False)


def spectra():
    ids = pd.concat([pd.read_csv(os.path.join(OUT, f)).sparcl_id for f in ["bt_meta.csv", "cand_meta.csv"]]).unique()
    todo = [i for i in ids if not os.path.exists(os.path.join(SPEC, i + ".npz"))]
    print(len(ids), "ids;", len(todo), "to fetch")
    for j in range(0, len(todo), 200):
        chunk = todo[j:j + 200]
        for k in range(4):
            try:
                r = c.retrieve(uuid_list=chunk, include=["sparcl_id", "wavelength", "flux", "ivar", "mask"], dataset_list=["DESI-DR1"], limit=500); break
            except Exception as e:
                print("retry", e); time.sleep(15)
        for rec in r.records:
            np.savez_compressed(os.path.join(SPEC, rec.sparcl_id + ".npz"), wavelength=np.asarray(rec.wavelength, np.float64),
                                flux=np.asarray(rec.flux, np.float32), ivar=np.asarray(rec.ivar, np.float32), mask=np.asarray(rec.mask, np.int32))
        print(j + len(chunk), "done", flush=True)


if __name__ == "__main__":
    {"meta": meta, "spectra": spectra}[sys.argv[1]]()
