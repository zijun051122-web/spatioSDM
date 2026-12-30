"""Reconstruct four consecutive, linked FIA surveys without exporting plot data."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import time

import pandas as pd
import requests

root = Path(sys.argv[1])
raw, work = root / "raw", root / "work/fia"
for path in (raw, work):
    path.mkdir(exist_ok=True, parents=True)
base = "https://apps.fs.usda.gov/fia/datamart/CSV/"
southern = {"AL", "AR", "FL", "GA", "KY", "LA", "MS", "NC", "OK", "SC", "TN", "TX", "VA"}
midwest = {"IA", "IL", "IN", "KS", "MI", "MN", "MO", "ND", "NE", "SD", "WI"}
if "--south" in sys.argv and "--midwest" in sys.argv:
    raise ValueError("Run one batch at a time.")
batch = "midwest" if "--midwest" in sys.argv else "south" if "--south" in sys.argv else "north"
hashes = {}
with Path(__file__).with_name("fia-sha256.csv").open(encoding="utf-8-sig") as f:
    files = dict(csv.reader(f.read().splitlines()[1:]))


def require(filename):
    path = raw / filename
    if not path.exists():
        for attempt in range(4):
            try:
                with requests.get(base + filename, stream=True, timeout=240) as response:
                    response.raise_for_status()
                    tmp = path.with_suffix(".part")
                    with tmp.open("wb") as dest:
                        for block in response.iter_content(2**20):
                            dest.write(block)
                    tmp.replace(path)
                break
            except requests.RequestException:
                if attempt == 3:
                    raise
                time.sleep(2**attempt)
    checksum = sha256()
    with path.open("rb") as data:
        for block in iter(lambda: data.read(2**20), b""):
            checksum.update(block)
    hashes[filename] = checksum.hexdigest()
    if hashes[filename] != files[filename] and "--fresh" not in sys.argv:
        raise ValueError(f"Updated FIA archive {filename}. Use the pinned snapshot "
                         "or start a separate, explicitly dated replication.")
    return path


def find_plots(state):
    keep = ["CN", "PREV_PLT_CN", "PLOT_STATUS_CD", "KINDCD", "DESIGNCD",
            "MEASYEAR", "COUNTYCD", "LAT", "LON"]
    p = pd.read_csv(require(state + "_PLOT.zip"), usecols=keep,
                    dtype={"CN": str, "PREV_PLT_CN": str}, encoding="latin1")
    p = p[(p.PLOT_STATUS_CD == 1) & (p.DESIGNCD == 1) & p.MEASYEAR.between(1998, 2025)]
    m = p.set_index("CN", verify_integrity=True).to_dict("index")
    sites, keys = [], []
    for last in sorted(p[p.MEASYEAR >= 2020].CN):
        chain = [last]
        while (len(chain) < 4 and m[chain[-1]]["KINDCD"] == 2 and
               m[chain[-1]]["PREV_PLT_CN"] in m):
            chain.append(m[chain[-1]]["PREV_PLT_CN"])
        if len(chain) != 4:
            continue
        chain.reverse()
        dates = [int(m[k]["MEASYEAR"]) for k in chain]
        if not (dates[0] <= 2008 < dates[1] <= 2014 < dates[2] <= 2019 < dates[3]):
            continue
        if len({m[k]["COUNTYCD"] for k in chain}) != 1:
            continue
        site = len(sites) + 1
        anchor = m[chain[1]]
        sites.append([site, anchor["COUNTYCD"], anchor["LAT"], anchor["LON"], *dates])
        keys.extend([[cn, site, t] for t, cn in enumerate(chain, 1)])
    index = pd.DataFrame(keys, columns=["PLT_CN", "site", "wave"])
    if index.PLT_CN.duplicated().any():
        raise ValueError("Repeated plot measurement")
    design = pd.DataFrame(sites, columns=["site", "county", "lat", "lon",
                                        "year1", "year2", "year3", "year4"])
    return design, index


def make(state, reference):
    design, index = find_plots(state)
    keys = ["CN", "PREV_TRE_CN", "PLT_CN", "STATUSCD", "DIA", "SUBP", "SPCD"]
    stream = pd.read_csv(require(state + "_TREE.zip"), usecols=keys, encoding="latin1",
                         dtype={"CN": str, "PREV_TRE_CN": str, "PLT_CN": str},
                         chunksize=50000)
    eligible = []
    for block in stream:
        ok = ((block.STATUSCD == 1) & (block.DIA >= 5) & block.SUBP.between(1, 4)
              & block.PLT_CN.isin(index.PLT_CN))
        eligible.append(block.loc[ok, ["CN", "PREV_TRE_CN", "PLT_CN", "SPCD"]])
    x = pd.concat(eligible).merge(index, on="PLT_CN", validate="m:1")
    x = x.merge(reference, on="SPCD", validate="m:1")
    # A survivor is a linked live record above the common size threshold
    # in the same plot and species. No reconstruction of hidden coordinates.
    links = x[["site", "SPCD", "wave", "CN"]].rename(columns={"CN": "PREV_TRE_CN"})
    links["wave"] += 1
    links["retained"] = 1
    x = x.merge(links, how="left", on=["site", "SPCD", "wave", "PREV_TRE_CN"],
                validate="m:1")
    if x.loc[x.retained == 1, "PREV_TRE_CN"].duplicated().any():
        raise ValueError("One-to-many linkage in forest panel")
    z = x.groupby(["site", "wave", "taxon"], as_index=False).agg(
        quantity=("CN", "size"), retained=("retained", "sum"))
    z["retained"] = z.retained.astype(int)
    design.to_csv(work / f"{state}_sites.csv", index=False)
    z.to_csv(work / f"{state}_counts.csv", index=False)
    print(state, len(design), "linked plots", flush=True)


ref = pd.read_csv(require("REF_SPECIES.csv"), encoding="latin1", usecols=["SPCD", "SCIENTIFIC_NAME"])
ref = ref.rename(columns={"SCIENTIFIC_NAME": "taxon"})
ref = ref[ref.taxon.str.fullmatch("[A-Z][a-z]+ [a-z]+", na=False)]
for st in sorted(k[:2] for k in files if k.endswith("_PLOT.zip")):
    region = "midwest" if st in midwest else "south" if st in southern else "north"
    if region == batch:
        make(st, ref)
with (work / f"{batch}-manifest.csv").open("w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["file", "sha256", "matches_archive"])
    for key, value in hashes.items():
        writer.writerow([key, value, value == files[key]])
