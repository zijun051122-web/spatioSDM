"""Stream the versioned Info Flora archive. Keep only coarse local data."""
from pathlib import Path
import csv
from collections import Counter
import requests
import hashlib
import sys
import zipfile

TAXA = """Abies alba
Picea abies
Pinus sylvestris
Acer platanoides
Acer pseudoplatanus
Betula pendula
Corylus avellana
Fagus sylvatica
Fraxinus excelsior
Quercus robur""".splitlines()

root = Path(sys.argv[1])
archive = root / "raw/InfoFlora131.zip"
archive.parent.mkdir(parents=True, exist_ok=True)
(root / "work").mkdir(exist_ok=True)
if not archive.exists():
    url = "https://ipt.gbif.ch/archive.do?r=infoflora-trac&v=1.31"
    tmp = archive.with_suffix(".part")
    with requests.get(url, stream=True, timeout=300) as r, tmp.open("wb") as f:
        r.raise_for_status()
        for chunk in r.iter_content(1024 * 1024):
            f.write(chunk)
    tmp.replace(archive)
checksum = hashlib.sha256()
with archive.open("rb") as data:
    for chunk in iter(lambda: data.read(1024 * 1024), b""):
        checksum.update(chunk)
if checksum.hexdigest() != "d657134542d860374465ac3f4787d5b634e5d203945d1023d2257a1fdcd7cb78":
    raise ValueError("Incorrect Info Flora ZIP. Use v1.31.")
non_target = Counter()
# Fail closed on schema or release drift. Geographic filtering is repeated
# with a national-grid transform in R. No raw records leave the cache.
with zipfile.ZipFile(archive) as z, (root / "work/flora.csv").open(
        "w", newline="", encoding="utf-8") as target:
    if z.getinfo("occurrence.txt").CRC != 669235318:
        raise ValueError("Use release 1.31 of the Swiss National Databank")
    output = csv.writer(target)
    output.writerow(["taxon", "yr", "lon", "lat", "uncertainty"])
    keep = {tuple(s.encode("ascii").split()) for s in TAXA}
    with z.open("occurrence.txt") as table:
        header = table.readline().rstrip().decode().split("\t")
        species, epithet, year, x, y, error, status = [
            header.index(k) for k in (
                "genus", "specificEpithet", "year", "decimalLongitude",
                "decimalLatitude", "coordinateUncertaintyInMeters", "occurrenceStatus"
            )]
        processed = 0
        for processed, line in enumerate(table, 1):
            row = line.rstrip(b"\r\n").split(b"\t")
            if len(row) != len(header):
                raise ValueError(f"Column count mismatch at {processed}")
            if row[status] != b"present":
                continue
            if not row[year].isdigit() or not (1996 <= int(row[year]) <= 2025):
                continue
            if not (row[x] and row[y] and row[error]):
                continue
            lon, lat, metres = float(row[x]), float(row[y]), float(row[error])
            if 8 <= lon <= 9.3 and 46.8 <= lat <= 47.6 and metres <= 3540:
                if (row[species], row[epithet]) not in keep:
                    non_target[int(row[year]), lon, lat, metres] += 1
                    continue
                name = (row[species] + b" " + row[epithet]).decode("ascii")
                output.writerow([name, int(row[year]), lon, lat, metres])
    print("Records read", processed)


with (root / "work/flora-effort.csv").open("w", newline="", encoding="utf-8") as f:
    output = csv.writer(f)
    output.writerow(["yr", "lon", "lat", "uncertainty", "other_records"])
    for key, n in non_target.items():
        output.writerow([*key, n])
