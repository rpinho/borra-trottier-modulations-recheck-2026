#!/usr/bin/env python3
"""Post-hoc helper: read Z, HELIO_RV, SEEING, MJD from LAMOST FITS headers. usage: header_meta.py LIST.csv OUT.csv"""
import sys, pandas as pd
from astropy.io import fits
df = pd.read_csv(sys.argv[1]); out = []
for p in df.path:
    h = fits.getheader(p, 0)
    out.append({"path": p, "rv_kms": h.get("Z", float("nan")) * 299792.458, "helio_rv": h.get("HELIO_RV"),
                "seeing": h.get("SEEING"), "mjd": h.get("MJD")})
pd.DataFrame(out).to_csv(sys.argv[2], index=False)
