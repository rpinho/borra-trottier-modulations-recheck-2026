"""Step 3: download LAMOST DR10 v2.0 LRS FITS for every BT16 match spectrum and every matched control into
data/raw/lamost_spec/<obsid>.fits.gz. Skips existing valid files, 8 parallel workers, retries with backoff,
atomic writes (.part then rename). Verifies each file opens with astropy and has a COADD extension.
Appends rows to data/raw/manifest_lamost.csv (file, url, bytes, sha256). Usage: fetch_3_lamost_spec.py [bt|controls|all]"""
import hashlib
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd
import requests
from astropy.io import fits
from fetch_common import DATA, LAMOST_SPEC, UA, log_failure

OUT = DATA / "raw/lamost_spec"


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


def get(obsid, retries=5):
    path = OUT / f"{obsid}.fits.gz"
    url = LAMOST_SPEC.format(obsid=obsid)
    if path.exists() and valid(path):
        return obsid, "exists", url, path
    for a in range(retries):
        try:
            r = requests.get(url, timeout=120, headers=UA)
            r.raise_for_status()
            if len(r.content) < 1000:
                raise RuntimeError(f"short body {len(r.content)} B: {r.content[:100]!r}")
            tmp = path.with_suffix(f".part{os.getpid()}")
            tmp.write_bytes(r.content)
            if not valid(tmp):
                tmp.unlink()
                raise RuntimeError("downloaded file failed FITS/COADD check")
            tmp.rename(path)
            return obsid, "downloaded", url, path
        except Exception as e:  # noqa: BLE001
            log_failure("LAMOST_FITS", url, f"attempt {a+1}: {e}")
            time.sleep(3 * 2 ** a)
    return obsid, "failed", url, None


def main(which="all"):
    OUT.mkdir(parents=True, exist_ok=True)
    ids = []
    if which in ("bt", "all"):
        ids += pd.read_csv(DATA / "bt_lamost_match.csv").obsid.astype(int).tolist()
    if which in ("controls", "all"):
        ids += pd.read_csv(DATA / "controls_matched.csv").obsid.astype(int).tolist()
    ids = sorted(set(ids))
    rows, stat = [], {"exists": 0, "downloaded": 0, "failed": 0}
    with ThreadPoolExecutor(8) as ex:
        futs = [ex.submit(get, i) for i in ids]
        for n, f in enumerate(as_completed(futs), 1):
            obsid, s, url, path = f.result()
            stat[s] += 1
            if path is not None:
                rows.append({"file": str(path.relative_to(DATA.parent)), "url": url,
                             "bytes": path.stat().st_size, "sha256": sha(path)})
            if n % 200 == 0:
                print(f"{n}/{len(ids)} {stat}", flush=True)
    man = DATA / "raw/manifest_lamost.csv"
    new = pd.DataFrame(rows)
    if man.exists():
        new = pd.concat([pd.read_csv(man), new]).drop_duplicates("file", keep="last")
    new.sort_values("file").to_csv(man, index=False)
    print(f"{which}: {len(ids)} obsids {stat}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
