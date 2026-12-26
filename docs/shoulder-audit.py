"""Reconstruct inference in ordinary (non-log) coordinates from study rows."""
import csv
from pathlib import Path
from math import isclose, prod, fsum
from collections import defaultdict
from statistics import mean

root = Path(__file__).resolve().parent
def read(stem):
    with (root/f"shoulder-{stem}.csv").open(encoding="utf-8-sig") as fp:
        return list(csv.DictReader(fp))

def check(x,y):
    assert isclose(float(x),float(y),rel_tol=2e-9,abs_tol=3e-12), (x,y)

raw = read("fresh-studies")
weights = read("weights")
labels = {s['dataset']:s['cluster'] for s in read('clusters')}
tests = read("inference")
assert len(tests)==6
for row in tests:
    mode = row["mode"]
    scheme = row["scheme"]
    z = [d for d in weights if d["scheme"]==scheme and d["mode"]==mode]
    clusters = defaultdict(list)
    for d in raw:
        if d["mode"]!=mode:
            continue
        i=d["dataset"]
        if scheme=="exclude_proxy" and i in ("steller_sea_lion","arctic_tern","montagus_harrier"):
            continue
        clusters[i if scheme=="separate" else labels[i]].append(d)
    n = sum(map(len,clusters.values()))
    j = len(clusters)
    check(row["N"],n)
    check(len(z),j)
    check(row["J"],j)
    for d in z:
        g = clusters[d["cluster"]]
        check(len(g)/n,d["w"])
        check(len(g),d["m"])
        check(mean(float(i["gamma"])-float(i["shoulder"]) for i in g), d["y"])
        check(mean(float(i["observed_min"]) for i in g),d["adverse"])
    w = [float(d['w']) for d in z]
    y = [float(d['y']) for d in z]
    B = .08000001
    check(row["delta"],fsum(a*b for a,b in zip(w,y)))
    terms=[]
    for alpha in [.2,.4,.6,.8,.95,.95/(j*max(w))]:
        slopes = [alpha*j*b for b in w]
        active=set()
        while True:
            level=(j-sum(slopes[i] for i in active))/(j-len(active))
            add={i for i,h in enumerate(slopes) if h>level}-active
            if not add:
                break
            active.update(add)
        num=prod(max(level,h)+h*d/B for h,d in zip(slopes,y))
        terms.append((alpha,num))
    def evidence(t):
        return mean(num/(1+a*t/B)**j for a,num in terms)
    check(evidence(0),row['E'])
    check(min(1,1/evidence(0)),row['p'])
    t=float(row["lower"])
    if t>-B+1e-12:
        check(evidence(t),40)
    else:
        assert evidence(-B)<=40+1e-8
    for field in ("null_keep","ceiling_keep"):
        r=[float(k[field]) for k in z]
        assert min(r)>=0 and max(r)<=1
        mu=fsum(float(k['w'])*(p*float(k['y'])+(1-p)*float(k['adverse'])) for p,k in zip(r,z))
        if field=="null_keep":
            check(prod(r),row["null_prob"])
            if prod(r)>0:
                assert mu<=1e-11
        else:
            check(mu,row["ceiling"])
            check(prod(r),row["prob"])
            assert prod(r)>.05
print("PASS: all 6 cluster tests, observed-alternative probabilities and 95% ceilings.")
