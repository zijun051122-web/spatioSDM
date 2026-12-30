"""Exact certificates of the information limit in paired Brier comparisons.

Each comparison uses the same set of studies for both target areas.
No random resampling, asymptotics or independent within-study replicates.
"""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import sys


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), Q(0))


def single(x):
    """Maximise prod(s) subject to dot(x, s)<=1 and 0<=s<=1."""
    if sum(x) <= 1:
        return [Q(1)] * len(x)
    rest = Q(1)
    for n, x0 in zip(range(len(x), 0, -1), sorted(x)):
        c = rest/n
        if x0 >= c:
            return [c/v if v > c else Q(1) for v in x]
        rest -= x0
    raise ArithmeticError("Inconsistent upper caps")


def joint(x, y):
    """Return feasible probabilities and a matching relaxation upper bound.

    x and y are cluster sums of study weights times (1 + observed gain).
    Rational arithmetic is exact for the released decimal values. The search
    need not land on the exact root. A primal and a relaxed bound bracket it.
    """
    if len(x) != len(y) or not x or min(x+y) < 0:
        raise ValueError("Expected paired non-negative caps")
    left, right = Q(0), Q(1)
    for step in range(84):
        w = [left, right][step] if step < 2 else (left+right)/2
        s = single([(1-w)*a+w*b for a, b in zip(x, y)])
        a, b = dot(x, s), dot(y, s)
        upper = prod(s)
        scale = max(1, a, b)
        feasible = [v/scale for v in s]
        if upper-prod(feasible) < Q(1, 10**14):
            assert dot(x, feasible) <= 1 and dot(y, feasible) <= 1
            assert all(0 < v <= 1 for v in feasible)
            return feasible, upper, w
        if b > a:
            left = w
        else:
            right = w
    raise ArithmeticError("Certificate not tight enough")


def rounded(q, up=False):
    # Outward rounding for the probability bounds.
    scale = 10**12
    n = -((-q*scale)//1) if up else (q*scale)//1
    return f"{n//scale}.{n%scale:012d}"


def self_test():
    for x, y, expected in (
        ([Q(0)], [Q(0)], Q(1)),
        ([Q(4, 5), Q(3, 5)], [Q(3, 5), Q(4, 5)], Q(25, 49)),
        ([Q(2)], [Q(1)], Q(1, 2)),
        ([Q(0), Q(1, 5), Q(9, 10)], [Q(0)]*3, Q(8, 9)),
    ):
        for a, b in [(x, y), (y, x)]:
            s, upper, _ = joint(a, b)
            assert prod(s) == expected == upper
    # A non-symmetric interior solution. Both constraints bind, s=(4/7,6/7).
    a = [Q(1), Q(1, 2)]
    b = [Q(2, 5), Q(9, 10)]
    s, upper, _ = joint(a, b)
    assert prod(s) <= Q(24, 49) <= upper
    assert Q(rounded(prod(s))) <= prod(s) <= upper <= Q(rounded(upper, True))


def table(folder, name):
    with (folder / (name+".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def comparisons():
    yield "main", "patch", ("carry", "history", "dual", "window"), 38
    for tag, n in [("neon", 32), ("replication", 7)]:
        yield tag, "patch", ("drmr", "mrangr", "mrangr_competition",
                              "geo_calibrated", "geo_exp_patch", "geo_power_patch"), n
    yield "points", "patch", ("drmr",), 9
    yield "Zurich_min1", "flow_patch", ("flow_calibrated", "flow_history"), 1

def run(folder):
    self_test()
    risks = table(folder, "by-project")
    pairs = {(r["study"], r["challenger"], r["model"], r["zone"]): r
             for r in table(folder, "paired") if r["metric"] == "brier"}
    primary = {(r["model"], r["zone"]): Q(r["simultaneous_lower"])
               for r in table(folder, "primary-inference")}
    summaries, witnesses = [], []
    zones = ("time", "region")
    for study, challenger, models, n in comparisons():
        def select(model, zone):
            return {r["project"]: (r["cluster"], Q(r["brier"])) for r in risks
                    if r["study"] == study and r["model"] == model and r["zone"] == zone}
        for model in models:
            delta = {}
            cluster = {}
            for zone in zones:
                mine, ref = select(challenger, zone), select(model, zone)
                assert len(mine) == n and mine.keys() == ref.keys()
                for project in mine:
                    label = mine[project][0]
                    assert label == ref[project][0] == cluster.setdefault(project, label)
                d = {p: ref[p][1]-mine[p][1] for p in mine}
                assert max(map(abs, d.values())) <= 1
                pair = pairs[study, challenger, model, zone]
                assert int(pair["units"]) == n
                assert abs(sum(d.values())/n-Q(pair["improvement"])) < Q(1, 10**11)
                delta[zone] = d
            assert len(cluster) == n
            for grouping in ("source", "individual"):
                if grouping == "individual" and len(set(cluster.values())) == n:
                    continue
                group = defaultdict(list)
                for p in sorted(cluster):
                    group[cluster[p] if grouping == "source" else p].append(p)
                x, y = [[sum(1+delta[z][p] for p in ids)/n for ids in group.values()]
                        for z in zones]
                a, b = sum(x)-1, sum(y)-1
                s, upper, w = joint(x, y)
                assert prod(s)+Q(1,10**14) >= (1+max(a, b, 0))**(-len(group))
                assert prod(s) <= min(prod(single(x)), prod(single(y)))
                assert -1+dot(s, x) <= 0 and -1+dot(s, y) <= 0
                key = dict(study=study, challenger=challenger, model=model, grouping=grouping)
                # Each exported cluster mass is rounded DOWN. Verify that the
                # released values alone define a feasible null distribution.
                safe = [Q(rounded(q)) for q in s]
                assert dot(safe, x) <= 1 and dot(safe, y) <= 1
                assert Q(rounded(upper, True))-Q(rounded(prod(safe))) < Q(1,10**9)
                for (label, ids), mass in zip(group.items(), safe):
                    witnesses.append(dict(**key, group=label, projects="|".join(ids),
                                          units=len(ids), weight=f"{len(ids)}/{n}",
                                          probability_observed=rounded(mass)))
                equal_mix = ""
                if study == "main" and grouping == "source":
                    equal_mix = float((primary[model, "time"]+primary[model, "region"])/2)
                summaries.append(dict(**key, units=n, groups=len(group),
                    gain_time=float(a), gain_region=float(b),
                    simultaneous_lower_balanced=equal_mix,
                    null_atom_lower=rounded(prod(safe)), null_atom_upper=rounded(upper, True),
                    relaxation_region_weight=float(w), null_gain_time=float(dot(safe, x)-1),
                    null_gain_region=float(dot(safe, y)-1)))
    save(folder/"joint-limits.csv", summaries)
    save(folder/"joint-witnesses.csv", witnesses)
    print(f"Verified {len(summaries)} bounds with {len(witnesses)} group probabilities.")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("tables"))
