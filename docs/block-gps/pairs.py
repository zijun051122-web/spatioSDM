"""Make anonymous 24-hour animal displacement summaries from cached Movebank
Data Repository files. Python 3.10+. No network, trajectory exports or scoring.
"""
import csv
import hashlib
import json
import math
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from itertools import groupby
from pathlib import Path
import re
import unicodedata

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
UTC = timezone.utc
MIN_DT = timedelta(hours=23, minutes=30)
MAX_DT = timedelta(hours=24, minutes=30)
MAX_PAIRS = 10
MIN_ANIMALS = 10
SOURCE = "https://datarepository.movebank.org/server/api/core/bitstreams/{}/content"
PERMITTED = re.compile(r"https?://creativecommons\.org/(?:publicdomain/zero/1\.0|licenses/by/[1-4]\.0)/?$", re.I)
HUMAN = re.compile(r"\b(?:homo\s+sapiens|human|person|people)\b", re.I)
DEVICE = re.compile(r"(?<![a-z])(?:test|dummy|calibration|stationary|static|human|person|vehicle|base[ _-]*station)(?![a-z])", re.I)
BAD_ID = {"", "na", "n/a", "null", "nullid", "unknown", "none", "unassigned", "nan"}
ISO = re.compile(r"\d{4}-\d\d-\d\d[ T]\d\d:\d\d:\d\d(?:\.\d{1,6})?(?:Z|[+-]\d\d:\d\d)?$")
REQUIRED = ("sensor-type", "visible", "timestamp", "location-long", "location-lat",
            "individual-local-identifier")
FILTER = ("GPS; visible=true; no marked outlier; finite lat/lon; animal ID; "
          "UTC; 23.5-24.5 h inclusive; earliest feasible start then first endpoint; "
          "disjoint; first eligible same year; up to 10; at least 10 animals; "
          "smallest eligible numeric study per first author")
COUNTS = ("rows", "short_row", "non_gps", "invisible", "outlier", "invalid_fix",
          "invalid_id", "suspect_device_or_human", "missing_taxon", "invalid_timestamp",
          "invalid_coords", "valid_rows", "marked_rows", "missing_id_and_taxon", "repeat_time", "conflicting_times",
          "taxon_conflict_ids", "usable_fixes", "tracked_ids", "unpaired_ids")
FIELDS = ("dataset", "study", "status", "reason", "first_author", "author", "species",
          "species_used", "title", "doi", "license", "source_url", "item_uuid", "file_url",
          "sha256", "file_details", "criteria", "catalog_animals", "catalog_locations",
          "files", "read_files", "skipped_files", *COUNTS, "eligible_animals", "eligible_pairs",
          "animals", "steps", "zeros", "first_year", "last_year", "year_counts",
          "min_hours", "max_hours", "mean_km", "max_km")


def unique(values):
    return "|".join(dict.fromkeys(t.strip() for v in values for t in v.split("|") if t.strip()))


def key_author(name):
    # Exact full first-author name except for canonical Unicode, case and spaces.
    return " ".join(unicodedata.normalize("NFC", name).casefold().split())


def metadata():
    """Take one snapshot. Files written later enter the next run."""
    entries = defaultdict(list)
    for path in sorted(CACHE.glob("entry*.json")):
        try:
            record = json.loads(path.read_text(encoding="utf8"))
        except (json.JSONDecodeError, UnicodeError):
            print("Incomplete metadata:", path.name)
            continue
        if str(record.get("study", "")).isdigit():
            entries[str(record["study"])].append(record)
    # Also disclose prospective candidates with no completed entry, including
    # humans excluded by fetch.py before downloading any trajectory.
    waiting = {}
    for page in range(5):
        path = CACHE / f"search{page}.json"
        if not path.is_file():
            continue
        try:
            objects = json.loads(path.read_text(encoding="utf8"))["_embedded"]["searchResult"]["_embedded"]["objects"]
        except (json.JSONDecodeError, KeyError):
            continue
        for r in objects:
            obj = r["_embedded"]["indexableObject"]
            def val(k):
                return "|".join(t["value"] for t in obj["metadata"].get(k, []))
            if val("dspace.entity.type") != "Datapackage":
                continue
            study = val("mdr.study.id")
            a = dict(study=study, uuid=obj["id"], name=obj["name"], doi=val("dc.identifier.doi"),
                     author=val("dc.contributor.author"), license=val("dc.rights.uri"),
                     n=val("mdr.animal.count"), m=val("mdr.location.count"),
                     species=val("dwc.ScientificName"), sensor=val("sensor.name"), files=[])
            if (study.isdigit() and study not in entries and "GPS" in a["sensor"]
                    and a["n"].isdigit() and int(a["n"]) >= MIN_ANIMALS
                    and a["m"].isdigit() and int(a["m"]) <= 180000
                    and a["doi"] and a["author"] and PERMITTED.fullmatch(a["license"])):
                waiting[study] = a
    for sid, record in waiting.items():
        entries[sid] = [record]
    return entries


def parse_time(s):
    s = s.strip()
    if not ISO.fullmatch(s):
        return None
    try:
        dt = datetime.fromisoformat(s.replace("Z", "+00:00"))
        return dt.replace(tzinfo=UTC) if dt.tzinfo is None else dt.astimezone(UTC)
    except (ValueError, OverflowError):
        return None


def distance_km(a, b):
    lat1, lon1 = map(math.radians, a)
    lat2, lon2 = map(math.radians, b)
    h = (math.sin((lat1-lat2)/2)**2 + math.cos(lat1)*math.cos(lat2)*
         math.sin((lon1-lon2)/2)**2)
    return 12742 * math.asin(math.sqrt(min(1.0, max(0.0, h))))


def first_pairs(fixes):
    """Record indices can never be reused, even at the next start."""
    valid = sorted(t for t, point in fixes.items() if point is not None)
    for year, same_year in groupby(valid, key=lambda t: t.year):
        tt = list(same_year)
        selected = []
        i, j = 0, 1
        while i < len(tt) and len(selected) < MAX_PAIRS:
            j = max(j, i+1)
            while j < len(tt) and tt[j]-tt[i] < MIN_DT:
                j += 1
            if j == len(tt):
                break
            if tt[j]-tt[i] <= MAX_DT:
                assert tt[i].year == year == tt[j].year
                assert not selected or selected[-1][1] < tt[i]
                selected.append((tt[i], tt[j]))
                i = j+1
            else:
                i += 1
        if selected:
            return [(year, distance_km(fixes[start], fixes[end]),
                     (end-start).total_seconds()/3600) for start, end in selected]
    return []


def audit_pairs(fixes, selected):
    # Different implementation: chronological scan across years, binary
    # search for the first end and a unit-sphere chord instead of haversine.
    def vector(point):
        a, b = map(math.radians, point)
        return math.cos(a)*math.cos(b), math.cos(a)*math.sin(b), math.sin(a)
    times = sorted(k for k,v in fixes.items() if v is not None)
    used = None
    n = 0
    for t in times:
        if used and (t<=used or t.year!=used.year):
            continue
        j = bisect_left(times,t+MIN_DT)
        if j==len(times):
            break
        u = times[j]
        if u.year != t.year or u>t+MAX_DT:
            continue
        year, km, hours = selected[n]
        angle = 2*math.asin(min(1.,math.dist(vector(fixes[t]),vector(fixes[u]))/2))
        assert year==t.year and hours==(u-t).total_seconds()/3600
        assert abs(km-6371*angle)<1e-7
        n += 1
        used = u
        if n==MAX_PAIRS:
            break
    assert len(selected)==n


def verify(desc):
    uid, _, n = desc[:3]
    if not re.fullmatch(r"[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}", uid):
        return "invalid_uuid"
    if len(desc) < 4 or not re.fullmatch(r"[0-9a-fA-F]{64}", str(desc[-1])):
        return "no_complete_sha256"
    path = CACHE/(uid+".csv")
    if not path.is_file():
        return "not_cached"
    if path.stat().st_size != int(n):
        return "size_mismatch"
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != desc[-1].lower():
        return "sha256_mismatch"
    return ""


def read_track(path, has_animal_taxon):
    """Stream a single file. No per-record values are written to disk."""
    cnt = Counter()
    points = defaultdict(dict)
    taxa = defaultdict(set)
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as f:
        reader = csv.reader(f, strict=True)
        names = [t.strip().casefold() for t in next(reader, [])]
        for src,dest in (("sensor-type-id","sensor-type"),
                         ("taxon-canonical-name","individual-taxon-canonical-name")):
            if src in names and dest not in names:
                names[names.index(src)] = dest
        if any(k not in names for k in REQUIRED):
            return "not_standard_gps_csv", cnt, points, taxa
        cols = {k: names.index(k) for k in REQUIRED}
        flags = [i for i, k in enumerate(names) if k.endswith("marked-outlier")]
        unmarked = {"", "0", "false", "no", "f", "na", "n/a", "null"}
        tax_col = names.index("individual-taxon-canonical-name") if "individual-taxon-canonical-name" in names else None
        tag_col = names.index("tag-local-identifier") if "tag-local-identifier" in names else None
        fix = names.index("gps:fix-type") if "gps:fix-type" in names else None
        raw = names.index("gps:fix-type-raw") if "gps:fix-type-raw" in names else None
        invalid_fix = {"0", "0.0", "1", "1.0", "1d", "no fix", "no_fix", "nofix", "invalid", "failed"}
        for row in reader:
            cnt["rows"] += 1
            if len(row) != len(names):
                cnt["short_row"] += 1
                continue
            if row[cols["sensor-type"]].strip().casefold() != "gps":
                cnt["non_gps"] += 1
                continue
            animal = row[cols["individual-local-identifier"]].strip()
            species = row[tax_col].strip() if tax_col is not None else ""
            # Includes stationary receiver tests mixed with animal deployments
            # in study 243688044. This audit count overlaps rejection reasons.
            if animal.casefold() in BAD_ID and species.casefold() in BAD_ID:
                cnt["missing_id_and_taxon"] += 1
            flagged = any(row[i].strip().casefold() not in unmarked for i in flags)
            if flagged:
                cnt["marked_rows"] += 1
            if row[cols["visible"]].strip().casefold() != "true":
                cnt["invisible"] += 1
                continue
            if flagged:
                cnt["outlier"] += 1
                continue
            if ((fix is not None and row[fix].strip().casefold() in invalid_fix) or
                    (raw is not None and row[raw].strip().casefold() in invalid_fix)):
                cnt["invalid_fix"] += 1
                continue
            if animal.casefold() in BAD_ID or "\ufffd" in animal:
                cnt["invalid_id"] += 1
                continue
            tag = row[tag_col] if tag_col is not None else ""
            if HUMAN.search(species) or DEVICE.search(animal) or DEVICE.search(tag) or DEVICE.search(species):
                cnt["suspect_device_or_human"] += 1
                continue
            if species.casefold() in BAD_ID:
                if not has_animal_taxon:
                    cnt["missing_taxon"] += 1
                    continue
                species = ""
            when = parse_time(row[cols["timestamp"]])
            if when is None:
                cnt["invalid_timestamp"] += 1
                continue
            try:
                lat = float(row[cols["location-lat"]])
                lon = float(row[cols["location-long"]])
                if not (-90 <= lat <= 90 and -180 <= lon <= 180):
                    raise ValueError
            except ValueError:
                cnt["invalid_coords"] += 1
                continue
            cnt["valid_rows"] += 1
            if species:
                taxa[animal].add(species)
            add_fix(points[animal], when, (lat,lon), cnt)
    assert cnt["rows"] == sum(cnt[k] for k in COUNTS[1:COUNTS.index("marked_rows")])
    return "", cnt, points, taxa


def add_fix(track, t, point, cnt):
    if t not in track:
        track[t] = point
    elif track[t] == point:
        cnt["repeat_time"] += 1
    else:
        # Remove the whole timestamp rather than choosing a favourable fix.
        if track[t] is not None and point is not None:
            cnt["conflicting_times"] += 1
        track[t] = None


def process(study, entries, authors, audit=False):
    def field(k):
        return unique(str(e.get(k, "")) for e in entries)
    first = entries[0].get("author", "").split("|")[0].strip()
    dois = unique(re.sub(r"^(?:doi:|https?://(?:dx\.)?doi\.org/)", "", t.strip(), flags=re.I)
                  for t in field("doi").split("|"))
    result = dict.fromkeys(FIELDS, "")
    result.update(dataset="GPS"+study, study=study, status="skipped", first_author=first,
                  author=field("author"), species=field("species"), title=field("name"),
                  doi=dois, license=field("license"), item_uuid=field("uuid"),
                  source_url=unique("https://doi.org/"+x for x in dois.split("|") if x),
                  criteria=FILTER, catalog_animals=field("n"), catalog_locations=field("m"),
                  animals=0, steps=0, eligible_animals=0, eligible_pairs=0)
    reason = ""
    if HUMAN.search(result["species"]):
        reason = "human_study"
    elif not first or not dois:
        reason = "missing_author_or_doi"
    elif any(not PERMITTED.fullmatch(e.get("license","")) for e in entries):
        reason = "license_not_cc0_or_by"
    elif len({key_author(e["author"].split("|")[0]) for e in entries}) > 1:
        reason = "ambiguous_primary_author"
    elif "GPS" not in field("sensor"):
        reason = "not_gps"
    files = {}
    for e in entries:
        for file in e.get("files", []):
            if len(file) >= 3 and len(file) > len(files.get(file[0], [])):
                files[file[0]] = file
    cnt, details = Counter(), []
    points = defaultdict(dict)
    tax = defaultdict(set)
    for uid, desc in sorted(files.items()):
        info = dict(uuid=uid,name=desc[1],bytes=desc[2],
                    sha256=desc[-1] if len(desc)>=4 else "")
        err = reason
        if not err:
            try:
                err = verify(desc)
                if not err:
                    err, tally, tracks, species = read_track(CACHE/(uid+".csv"),bool(result["species"]))
                    if not err:
                        cnt.update(tally)
                        info["rows"] = tally["rows"]
                        info["valid_rows"] = tally["valid_rows"]
                        for animal, fixes in tracks.items():
                            previous = points[animal]
                            if not previous:
                                points[animal] = fixes
                            else:
                                for t, pt in fixes.items():
                                    add_fix(previous, t, pt, cnt)
                            tax[animal].update(species[animal])
            except (OSError, csv.Error, ValueError) as exc:
                err = "file_error_"+type(exc).__name__
        info["status"] = err or "read"
        details.append(info)
    read = [i for i in details if i["status"] == "read"]
    result.update(files=len(details),read_files=len(read),skipped_files=len(details)-len(read),
                  sha256="|".join(i["sha256"] for i in read),
                  file_url="|".join(SOURCE.format(i["uuid"]) for i in read),
                  file_details=json.dumps(details, ensure_ascii=False,separators=(",",":")))
    pairs = {}
    for animal, fixes in points.items():
        if len(tax[animal]) > 1:
            cnt["taxon_conflict_ids"] += 1
            continue
        cnt["usable_fixes"] += sum(v is not None for v in fixes.values())
        cnt["tracked_ids"] += 1
        p = first_pairs(fixes)
        if audit:
            audit_pairs(fixes,p)
        if p:
            pairs[animal] = p
        else:
            cnt["unpaired_ids"] += 1
    result.update({key:cnt[key] for key in COUNTS})
    result.update(eligible_animals=len(pairs),eligible_pairs=sum(map(len,pairs.values())),
                  species_used=unique(sorted({s for a in pairs for s in tax[a]})))
    if not reason:
        if not details:
            reason = "no_entry_or_no_csv"
        elif not read:
            reason = "no_verified_gps_file"
        elif not cnt["valid_rows"] and cnt["invalid_timestamp"]:
            reason = "unusable_timestamp"
        elif not cnt["valid_rows"] and cnt["non_gps"]==cnt["rows"]:
            reason = "no_gps_sensor_rows"
        elif len(pairs) < MIN_ANIMALS:
            reason = "fewer_than_10_animals"
        elif key_author(first) in authors:
            reason = "same_first_author_as_"+authors[key_author(first)]
    if reason:
        result["reason"] = reason
        return result, []
    authors[key_author(first)] = study
    def sort_key(animal):
        return hashlib.sha256((study+"\0"+animal).encode("utf8")).digest()
    rows = []
    hours = []
    for rank, animal in enumerate(sorted(pairs,key=sort_key),1):
        p = pairs[animal]
        assert 1 <= len(p) <= MAX_PAIRS and len({v[0] for v in p})==1
        for year,km,h in p:
            assert 23.5 <= h <= 24.5 and math.isfinite(km) and km>=0
            rows.append((result["dataset"],"daily",f"A{rank:05d}",year,km))
            hours.append(h)
    years = Counter(v[3] for v in rows)
    distances = [v[4] for v in rows]
    result.update(status="included",animals=len(pairs),steps=len(rows),
                  zeros=distances.count(0),first_year=min(years),last_year=max(years),
                  year_counts=json.dumps(dict(sorted(years.items())),separators=(",",":")),
                  min_hours=min(hours),max_hours=max(hours),
                  mean_km=sum(distances)/len(rows),max_km=max(distances))
    return result, rows


def check_matching():
    start = datetime(2011,1,1,tzinfo=UTC)
    fixes = {start+timedelta(minutes=n):(0.,float(i))
             for i,n in enumerate([0,1410,1440,2910,2911,4351,5791])}
    a = first_pairs(fixes)
    assert len(a)==3 and a[0][2]==23.5 and a[1][2]==24.5 and a[2][2]==24
    assert math.isclose(a[0][1],math.pi*6371/180)
    last = datetime(2011,12,31,tzinfo=UTC)
    b = first_pairs({last+timedelta(days=i):(0.,0.) for i in range(32)})
    assert len(b)==10 and all(v==(2012,0.,24.) for v in b)
    c = first_pairs({start+timedelta(days=i):(1.,0.) for i in (0,1,365,366)})
    assert c==[(2011,0.,24.)]
    assert parse_time("2018-01-01 00:00:0S") is None
    assert parse_time("2018-01-01 00:00:00+02:00").year==2017


def main():
    check_matching()
    authors = {}
    entries = metadata()
    seen = []
    steps = []
    for study in sorted(entries,key=int):
        row, samples = process(study, entries[study], authors, "--audit" in sys.argv[1:])
        steps.extend(samples)
        seen.append(row)
    kept = [a for a in seen if a["status"]=="included"]
    assert len(authors)==len(kept) and len(steps)==sum(r["steps"] for r in kept)
    if not entries:
        raise SystemExit("No cached search or entry snapshots found. No output written.")
    with (ROOT/"manifest.csv").open("w",newline="",encoding="utf8") as f:
        writer=csv.DictWriter(f,fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(seen)
    with (ROOT/"steps.csv").open("w",newline="",encoding="utf8") as f:
        writer=csv.writer(f)
        writer.writerow(("dataset","series","group","year","distance"))
        writer.writerows(steps)
    print("Candidates",len(seen),"included",len(kept),"animals",sum(a["animals"] for a in kept),
          "steps",len(steps),"zeros",sum(a["zeros"] for a in kept))
    print(dict(Counter(a["reason"] for a in seen if a["status"]=="skipped")))


if __name__=="__main__":
    main()
