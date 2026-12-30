"""Extract the source bibliography and licences for all 40 screened projects."""
from pathlib import Path
from hashlib import sha256
import csv
import re
import sys
import requests

root = Path(sys.argv[1])
dest = root / "tables"
archive = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "data"
archive.mkdir(exist_ok=True, parents=True)


def read(address, checksum):
    path = archive / address
    if not path.exists():
        response = requests.get(
            "https://zenodo.org/records/15222193/files/" + address + "?download=1", timeout=180)
        response.raise_for_status()
        path.write_bytes(response.content)
    if sha256(path.read_bytes()).hexdigest() != checksum:
        raise ValueError(f"Unexpected BioTIME release: {address}")
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


meta = read("biotime_v2_metadata_15April25.csv",
            "dbaf9a0f24ee6131e5068bdc55596f7e246dc53f38d71b2a4e1794af9f94ba0a")
refs = read("references_biotime_v2_15April25.csv",
            "5f137018a8d42265e57873004f1053d41881d1801787ec93f4f18342e73dc0cc")
with (root / "results/selection.csv").open(encoding="utf-8-sig") as f:
    ids = {r["id"]: r["project"] for r in csv.DictReader(f)}
meta = {r["STUDY_ID"]: r for r in meta if r["STUDY_ID"] in ids}
if len(meta) != 40:
    raise ValueError("Incomplete metadata")
with (dest / "biotime-sources.csv").open("w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["id", "project", "title", "attribution", "permissions",
                     "source", "archive_citation_ids"])
    for key in ids:
        r = meta[key]
        link = r["WEB_LINK"].strip()
        if not re.match(r"https?://\w", link):
            link = "https://doi.org/10.5281/zenodo.15222193"
        cite = [a["CITATION_ID"] for a in refs if a["STUDY_ID"] == key]
        writer.writerow([key, ids[key], r["TITLE"], r["CONTACT_1"], r["PERMISSIONS"],
                         link, " ".join(cite)])
# Keep attribution, titles and bibliographic fields, excluding free-text
# annotations or any personal correspondence.
with (dest / "biotime.bib").open("w", encoding="utf-8") as f:
    for r in refs:
        if r["STUDY_ID"] in ids:
            lines = r["BIB"].strip().splitlines()
            f.write("\n".join(line for line in lines if not re.match(
                r"\s*(Annote|Abstract|Note)\s*=", line, flags=re.I)) + "\n\n")
