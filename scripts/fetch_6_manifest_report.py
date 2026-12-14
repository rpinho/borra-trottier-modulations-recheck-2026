"""Step 5: data/fetch_manifest.csv (file, source URL, bytes, sha256) for the files this lane's fetch_* scripts
requested, plus count summary printed for _work/FETCH_REPORT.md. No spectral content is read."""
import pandas as pd
from fetch_common import DATA, WORK, FAILLOG

parts = [pd.read_csv(p) for p in (DATA / "raw/manifest_lamost.csv", DATA / "raw/manifest_sdss.csv") if p.exists()]
man = pd.concat(parts).drop_duplicates("file").sort_values("file")
btm = pd.read_csv(DATA / "bt_lamost_match.csv")
ctrl = pd.read_csv(DATA / "controls_matched.csv")
want_l = {f"data/raw/lamost_spec/{o}.fits.gz" for o in set(btm.obsid) | set(ctrl.obsid)}
man_l = man[man.file.str.startswith("data/raw/lamost_spec/")]
man = pd.concat([man_l[man_l.file.isin(want_l)], man[man.file.str.startswith("data/raw/sdss_spec/")]])
man.to_csv(DATA / "fetch_manifest.csv", index=False)
fails = pd.read_csv(FAILLOG, sep="\t", header=None, names=["t", "kind", "target", "msg"]) if FAILLOG.exists() else None
print("manifest rows", len(man), "lamost", man.file.str.contains("lamost_spec").sum(),
      "sdss", man.file.str.contains("sdss_spec").sum(), "bytes", man.bytes.sum())
print("lamost wanted", len(want_l), "missing", len(want_l - set(man_l.file)))
for m in ("bt", "controls"):
    p = DATA / f"raw/sdss_fetch_status_{m}.csv"
    if p.exists():
        print("sdss", m, pd.read_csv(p).status.value_counts().to_dict())
if fails is not None:
    print("failure log lines by kind", fails.kind.value_counts().to_dict())
