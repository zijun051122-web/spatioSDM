"""NEON historic capture archive. No model calls, coordinates or tags exported."""
import csv
import hashlib
import math
import re
import tempfile
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

URL = "https://ndownloader.figshare.com/files/9167545"
SIZE = 22277759
MD5 = "c45114f22ce9afacc54abf75cb5bfc7b"
CACHE = Path(tempfile.gettempdir())/"spatioSDM-shoulder-neon"
OUT = Path(__file__).resolve().parent/"distances.csv"


def download():
    CACHE.mkdir(exist_ok=True)
    src = CACHE/"raw_NEON_mammal_data.csv"
    if not src.exists():
        import requests
        parts = []
        # Small ranges keep retries local on a slow archive connection.
        for start in range(0, SIZE, 500000):
            end = min(start+500000, SIZE)-1
            for attempt in range(4):
                try:
                    r = requests.get(URL,headers={"Range":f"bytes={start}-{end}"},timeout=60)
                    r.raise_for_status()
                    if r.status_code==200 and len(r.content)==SIZE:
                        parts = [r.content]
                        break
                    if (r.status_code==206 and len(r.content)==end-start+1 and
                            r.headers["Content-Range"]==f"bytes {start}-{end}/{SIZE}"):
                        parts.append(r.content)
                        break
                except (requests.RequestException,KeyError):
                    if attempt==3:
                        raise
            else:
                raise IOError("Incomplete Figshare download")
            if len(parts[0])==SIZE:
                break
        payload = b"".join(parts)
        if len(payload)!=SIZE or hashlib.md5(payload).hexdigest()!=MD5:
            raise IOError("Figshare archive checksum mismatch")
        src.write_bytes(payload)
    if src.stat().st_size!=SIZE or hashlib.md5(src.read_bytes()).hexdigest()!=MD5:
        raise IOError("Cached archive checksum mismatch")
    return src


def mark(r):
    # Different vintages record the tag in different columns. Strip the
    # documented domain prefix if present; do not guess missing digits.
    raw = r["individualID"] if r["date"][:4]<"2015" else r["tagID"]
    tag = raw.strip().removeprefix(f"NEON.MAM.{r['domainID']}.")
    if re.fullmatch("[A-Za-z0-9]{4,8}",tag) and any(c.isdigit() for c in tag):
        return r["siteID"], tag
    return None


def station(s):
    if not re.fullmatch(r"[A-J](?:[1-9]|10)",s):
        return None
    return ord(s[0])-65, int(s[1:])-1


def match(rows):
    rows.sort(key=lambda v:v["date"])
    j = rows[0]
    if j["lifeStage"]!="juvenile" or j["recapture"]!="N":
        return None
    a = next((r for r in rows if r["lifeStage"]=="adult"),None)
    if not a or a["recapture"]!="Y" or a["plotID"]!=j["plotID"]:
        return None
    # Never try a later adult if the first adult fails. Examine no dates
    # beyond this record when deciding whether an earlier pair is valid.
    hist = [r for r in rows if r["date"]<=a["date"]]
    if len({r["date"] for r in hist})!=len(hist):
        return None
    if len({r["taxonID"] for r in hist})!=1:
        return None
    if len({r["sex"] for r in hist if r["sex"] in ("M","F")})>1:
        return None
    if any(r["recapture"]=="N" for r in hist[1:]) or any(r["fate"]=="dead" for r in hist[:-1]):
        return None
    for r in (j,a):
        if (r["trapStatus"] not in ("NA","5") or r["taxonRank"]!="species"
            or r["taxonProtocolCategory"]!="target" or r["fate"]=="nontarget"
            or r["replacedTag"] not in ("","NA") or r["plotID"] in ("","NA")):
            return None
    t0,t1 = date.fromisoformat(j["date"]),date.fromisoformat(a["date"])
    days = (t1-t0).days
    if days<=0 or (days<30 and t0.year==t1.year):
        return None
    start, end = station(j["trapCoordinate"]), station(a["trapCoordinate"])
    if not start or not end:
        return None
    km = math.dist(start,end)*.01
    assert abs(km-.01*math.sqrt(sum((x-y)**2 for x,y in zip(start,end))))<1e-14
    return a["siteID"]+" "+a["scientificName"], a["plotID"], t1.year, km, days, t0.year


def main():
    marked = defaultdict(list)
    sites = set()
    with download().open(encoding="latin1",newline="") as f:
        for n,r in enumerate(csv.DictReader(f),1):
            sites.add(r["siteID"])
            tag = mark(r)
            if tag:
                marked[tag].append(r)
    groups = defaultdict(list)
    sensitivity = defaultdict(Counter)
    for seq in marked.values():
        pair = match(seq)
        if pair:
            groups[pair[0]].append(pair[1:])
            # Audit later contradictions only. No information after the
            # endpoint is allowed to select captures or form distances.
            j = next(i for i,r in enumerate(seq) if r["lifeStage"]=="adult")
            after = seq[j+1:]
            report = sensitivity[pair[0]]
            report["cf_species"] += any(seq[i]["identificationQualifier"]=="cf. species"
                                         for i in (0,j))
            report["later_taxon_change"] += any(r["taxonID"]!=seq[j]["taxonID"] for r in after)
            report["later_immature"] += any(r["lifeStage"] in ("juvenile","subadult")
                                             for r in after)
    print("Records",n,"sites",len(sites),"tag keys",len(marked),
          "pairs",sum(map(len,groups.values())),"site-species",len(groups))
    out = []
    # Keep repeat visits to a station grid linked across species and years.
    codes = {}
    for label, pairs in sorted(groups.items()):
        grids = sorted({v[0] for v in pairs})
        years = Counter(v[1] for v in pairs)
        if len(pairs)<10 or len(grids)<2 or len(years)<2 or not any(v[2]>0 for v in pairs):
            continue
        print(label,len(pairs),"grids",len(grids),"years",dict(sorted(years.items())),
              "zeros",sum(v[2]==0 for v in pairs),
              "range days",min(v[3] for v in pairs),max(v[3] for v in pairs),
              "across years",sum(v[1]!=v[4] for v in pairs))
        print("Quality flags (descriptive only)",dict(sensitivity[label]))
        for plot,year,km,_,_ in pairs:
            code = codes.setdefault((label.split()[0],plot), "grid%02d"%(len(codes)+1))
            out.append(("NEON",label,code,year,km))
    if not out:
        raise ValueError("No eligible series")
    with OUT.open("w",encoding="utf8",newline="") as f:
        w = csv.writer(f)
        w.writerow(("dataset","series","group","year","distance"))
        w.writerows(sorted(out))


if __name__=="__main__":
    main()
