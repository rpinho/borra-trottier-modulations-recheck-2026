"""Step 4: SDSS DR17 'lite' spectra into data/raw/sdss_spec/spec-PPPP-MJD-FFFF.fits.
Mode 'bt': the 228 BT16 stars (plate/mjd/fiber from BT16 Tables 1-2).
Mode 'controls': rows of data/controls_sdss.csv (from fetch_5_controls_sdss_xmatch.py).
Legacy SDSS/SEGUE (mjd < 55000) tries run2d 26, 104, 103 under /sas/dr17/sdss/spectro/redux/;
BOSS/eBOSS (mjd >= 55000) tries /sas/dr17/eboss/spectro/redux/v5_13_2/ first, then the legacy run2ds
(some SEGUE-2 plates were observed after MJD 55000). Records the working URL.
Verifies each file opens with astropy and has COADD. Writes data/raw/manifest_sdss.csv and
data/raw/sdss_fetch_status_<mode>.csv."""
import hashlib
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import requests
from astropy.io import fits
from fetch_common import DATA, UA, log_failure, load_bt

OUT = DATA / "raw/sdss_spec"
SAS = "https://data.sdss.org/sas/dr17"


def urls(plate, mjd, fiber):
    name = f"spec-{plate:04d}-{mjd}-{fiber:04d}.fits"
    if mjd >= 55000:
        return name, [f"{SAS}/eboss/spectro/redux/v5_13_2/spectra/lite/{plate:04d}/{name}"] + [
            f"{SAS}/sdss/spectro/redux/{r}/spectra/lite/{plate:04d}/{name}" for r in ("104", "26", "103")]
    order = ["104", "26", "103"] if plate >= 2800 else ["26", "104", "103"]
    return name, [f"{SAS}/sdss/spectro/redux/{r}/spectra/lite/{plate:04d}/{name}" for r in order]


def valid(path):
    try:
        with fits.open(path, memmap=False) as h:
            return "COADD" in h
    except Exception:  # noqa: BLE001
        return False


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def get(pmf, retries=4):
    plate, mjd, fiber = map(int, pmf)
    name, cands = urls(plate, mjd, fiber)
    path = OUT / name
    if path.exists() and valid(path):
        return dict(name=name, status="exists", url="")
    for url in cands:
        for a in range(retries):
            try:
                r = requests.get(url, timeout=180, headers=UA)
                if r.status_code == 404:
                    log_failure("SDSS_404", url, "404 (trying next run2d if any)")
                    break
                r.raise_for_status()
                tmp = path.with_suffix(f".part{os.getpid()}")
                tmp.write_bytes(r.content)
                if not valid(tmp):
                    tmp.unlink()
                    raise RuntimeError("FITS/COADD check failed")
                tmp.rename(path)
                return dict(name=name, status="downloaded", url=url)
            except Exception as e:  # noqa: BLE001
                log_failure("SDSS", url, f"attempt {a+1}: {e}")
                time.sleep(5 * 2 ** a)
    return dict(name=name, status="failed", url="")


def main(mode):
    OUT.mkdir(parents=True, exist_ok=True)
    if mode == "bt":
        t = load_bt()[["plate", "mjd", "fiber"]]
    else:
        t = pd.read_csv(DATA / "controls_sdss.csv")[["sdss_plate", "sdss_mjd", "sdss_fiber"]]
        t.columns = ["plate", "mjd", "fiber"]
    t = t.drop_duplicates()
    with ThreadPoolExecutor(8) as ex:
        res = pd.DataFrame(list(ex.map(get, t.itertuples(index=False))))
    res.to_csv(DATA / f"raw/sdss_fetch_status_{mode}.csv", index=False)
    man = DATA / "raw/manifest_sdss.csv"
    old = pd.read_csv(man) if man.exists() else pd.DataFrame(columns=["file", "url", "bytes", "sha256"])
    oldurl = dict(zip(old.file, old.url))
    rows = []
    for r in res[res.status != "failed"].itertuples():
        p = OUT / r.name
        f = str(p.relative_to(DATA.parent))
        rows.append(dict(file=f, url=r.url or oldurl.get(f, ""), bytes=p.stat().st_size, sha256=sha(p)))
    new = pd.concat([old, pd.DataFrame(rows)]).drop_duplicates("file", keep="last")
    new.sort_values("file").to_csv(man, index=False)
    print(mode, res.status.value_counts().to_dict())


if __name__ == "__main__":
    main(sys.argv[1])
