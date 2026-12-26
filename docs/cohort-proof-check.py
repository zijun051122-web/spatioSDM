"""Verify the finite-sample calculations independently with Python stdlib.
Usage: python docs/cohort-proof-check.py  (no raw or protected identifiers).
"""
from pathlib import Path
from collections import defaultdict
from math import prod, sqrt, fsum, floor, isclose
import csv

ROOT = Path(__file__).resolve().parent
def rows(name):
    with (ROOT / ("cohort-" + name + ".csv")).open(encoding="utf-8-sig") as fp:
        return list(csv.DictReader(fp))

def equal(a, b):
    assert isclose(float(a), float(b), rel_tol=1e-9, abs_tol=2e-12), (a, b)

def terms(y, w, bound):
    n = len(w)
    for a in (.2, .4, .6, .8, .95, .95 / (n * max(w))):
        slopes = [a * n * wi for wi in w]
        active = set()
        while True:
            base = (n - sum(slopes[i] for i in active)) / (n - len(active))
            more = {i for i,h in enumerate(slopes) if h > base} - active
            if not more:
                break
            active |= more
        offsets = [max(base, h) for h in slopes]
        equal(sum(offsets), n)
        numerator = prod(c + u*h/bound for c,u,h in zip(offsets,y,slopes))
        yield a, numerator

def verify_e(sm, v):
    y = [float(a["y"]) for a in v]
    w = [int(a["m"]) / int(sm["studies"]) for a in v]
    equal(sum(w),1)
    equal(len(w),sm["J"])
    equal(sum(x*b for x,b in zip(y,w)),sm["delta"])
    bound = .00020001 if sm["model"] == "peak" else .08000001
    cs = list(terms(y,w,bound))
    def ev(t):
        return sum(p/(1 + a*t/bound)**len(w) for a,p in cs) / len(cs)
    equal(ev(0),sm["E"])
    equal(min(1,1/ev(0)),sm["p"])
    lower = float(sm["lower"])
    if lower > -bound:
        equal(ev(lower),40)
    else:
        assert ev(lower) <= 40 + 1e-8
    for col, out, replacement in (("r_support","support",None),
                                  ("r_zero","same_zero","same_zero"),
                                  ("r_year","same_year","same_year")):
        if sm[out] == "NA":
            continue
        r = [float(a[col]) for a in v]
        bad = [float(a[replacement]) if replacement else -bound for a in v]
        assert all(0<=p<=1 for p in r)
        delta = fsum(b*(p*z + (1-p)*a) for b,p,z,a in zip(w,r,y,bad))
        assert -1e-10 <= delta <= 1e-12, delta
        equal(prod(r),sm[out])

def verify_flips(v, scenarios):
    n = len(v)
    w = [int(a["m"]) / sum(int(b["m"]) for b in v) for a in v]
    y = [float(a["y"]) for a in v]
    r = []
    for mask in range(1,1<<n):
        idx = [i for i in range(n) if (1<<i) & mask]
        s = min(1,fsum(w[i] for i in idx))
        if len(idx)==n:
            s = 1.
        r.append((fsum(w[i]*y[i] for i in idx),s,sqrt(s*(1-s))))
    for tau in sorted({float(a["tau"]) for a in scenarios}):
        values = sorted((u-tau*h-1e-13)/s for u,s,h in r)
        count = 1+sum(z<=0 for z in values)
        for a in scenarios:
            if float(a["tau"])!=tau:
                continue
            mass = float(a["q"])**n
            k = floor(.05/mass)
            equal(a["p"],min(1,mass*count))
            equal(a["lower"],values[k-1] if k else float("-inf"))

def run():
    grouped = defaultdict(list)
    for a in rows("weights"):
        grouped[a["panel"],a["mode"]].append(a)
    sm = rows("inference")
    sense = rows("symmetry")
    assert len(sm)==14 and len(sense)==210
    for a in sm:
        v = grouped[a["panel"],a["mode"]]
        verify_e(a,v)
        variants = [s for s in sense if s["panel"]==a["panel"] and s["mode"]==a["mode"]]
        if variants:
            verify_flips(v,variants)
    print("PASS: 14 weighted cluster tests, two-archive nulls and 210 sign sensitivity cases.")
if __name__=="__main__":
    run()
