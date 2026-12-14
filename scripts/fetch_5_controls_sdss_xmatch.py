"""Step 4a: which BT16-match and control LAMOST spectra have SDSS spectra, via LAMOST TAP xmatch_obs.sdssdr14.
The sync endpoint times out on this table (lamost_obsid not indexed), so one async UWS job is used, with an IN
list of all obsids. The job URL is cached in _work/xmatch_job_url.txt so a rerun resumes polling.
specobjid decoding (DR14 bit layout): plate=id>>50, fiber=(id>>38)&0xFFF, mjd=((id>>24)&0x3FFF)+50000.
Outputs data/controls_sdss.csv (controls with specobjid>0) and data/raw/xmatch_sdssdr14_rows.csv (all rows)."""
import io
import time
import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from fetch_common import DATA, WORK, UA, log_failure

ASYNC = "https://www.lamost.org/dr10/v2.0/voservice/tap/async"
JOBF = WORK / "xmatch_job_url.txt"


def submit(q):
    r = requests.post(ASYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q}, headers=UA,
                      allow_redirects=False, timeout=120)
    job = r.headers["Location"]
    for a in range(5):
        try:
            requests.post(job + "/phase", data={"PHASE": "RUN"}, headers=UA, timeout=60)
            break
        except Exception as e:  # noqa: BLE001  (server sometimes drops this response; phase still changes)
            log_failure("TAP_ASYNC", job + "/phase", e)
            if requests.get(job + "/phase", timeout=60).text.strip() != "PENDING":
                break
    return job


def main():
    ctrl = pd.read_csv(DATA / "controls_matched.csv")
    btm = pd.read_csv(DATA / "bt_lamost_match.csv")
    ids = sorted(set(ctrl.obsid.astype(int)) | set(btm.obsid.astype(int)))
    q = ("SELECT lamost_obsid, objid, specobjid, distance_degree, lamost_ra, lamost_dec "
         f"FROM xmatch_obs.sdssdr14 WHERE lamost_obsid IN ({','.join(map(str, ids))})")
    job = JOBF.read_text().strip() if JOBF.exists() else None
    if not job:
        job = submit(q)
        JOBF.write_text(job + "\n")
    print("job", job, flush=True)
    while True:
        try:
            ph = requests.get(job + "/phase", headers=UA, timeout=60).text.strip()
        except Exception as e:  # noqa: BLE001
            log_failure("TAP_ASYNC", job, e)
            ph = "?"
        if ph == "COMPLETED":
            break
        if ph in ("ERROR", "ABORTED"):
            log_failure("TAP_ASYNC", job, requests.get(job + "/error", timeout=60).text[:300])
            JOBF.unlink()
            raise SystemExit(f"job {ph}")
        time.sleep(30)
    r = requests.get(job + "/results/result", headers=UA, timeout=600)
    df = parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
    df.to_csv(DATA / "raw/xmatch_sdssdr14_rows.csv", index=False)
    s = df[df.specobjid.fillna(0).astype("int64") > 0].copy()
    sid = s.specobjid.astype("int64").to_numpy().astype(np.uint64)
    s["sdss_plate"] = (sid >> np.uint64(50)).astype(int)
    s["sdss_fiber"] = ((sid >> np.uint64(38)) & np.uint64(0xFFF)).astype(int)
    s["sdss_mjd"] = (((sid >> np.uint64(24)) & np.uint64(0x3FFF)) + np.uint64(50000)).astype(int)
    s = s.rename(columns={"lamost_obsid": "obsid"})
    c = ctrl[["bt_key", "rank", "obsid"]].merge(s, on="obsid")
    c.to_csv(DATA / "controls_sdss.csv", index=False)
    b = btm[["bt_key", "obsid", "plate", "bt_mjd", "fiber"]].merge(s, on="obsid")
    b.to_csv(DATA / "raw/bt_sdss_xmatch_check.csv", index=False)
    print(f"xmatch rows {len(df)}; with specobjid {len(s)}; controls with SDSS spectrum {c.obsid.nunique()} "
          f"(BT stars covered {c.bt_key.nunique()}); BT match spectra with SDSS spectrum {len(b)}")


if __name__ == "__main__":
    main()
