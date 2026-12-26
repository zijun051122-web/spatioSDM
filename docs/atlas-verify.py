"""Independent verification of the field tables. Only the standard library is required."""
from csv import DictReader, DictWriter
from collections import defaultdict
from statistics import mean
from pathlib import Path
from math import isclose, prod
import sys

root = Path(__file__).resolve().parent


def load(name):
    with (root / ("atlas-" + name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(DictReader(f))


def close(a, b):
    assert isclose(float(a), float(b), rel_tol=2e-11, abs_tol=2e-12), (a, b)


def groups(rows, *cols):
    ans = defaultdict(list)
    for row in rows:
        ans[tuple(row[x] for x in cols)].append(row)
    return ans


def avg(rows, field="mse"):
    return mean(float(r[field]) for r in rows if r[field] not in ("NA", "NaN"))


scores, audit, settings = load("scores"), load("audit"), load("kernels")
projects = sorted({r["project"] for r in scores})
assert len(projects) == 3 and len(scores) == 768 and len(audit) == 48
assert len(settings) == 60
for (project, sp), rows in groups(settings, "project", "species").items():
    assert len(rows) == 5 and sum(r["selected"] == "TRUE" for r in rows) == 1
    base = {"france": 2006, "HubbardBrook": 2012, "NAAMP_MN": 2011}[project]
    assert all(int(r["last"]) <= base and int(r["projections"]) == 3 for r in rows)
    assert all(float(r["mae_cloglog"]) < 1e-5 < float(r["mae_logistic"]) for r in rows)

by = groups(scores, "project", "species", "scenario", "year")
assert len(by) == len(audit)
for item in audit:
    key = tuple(item[x] for x in ("project", "species", "scenario", "year"))
    rows = by[key]
    assert len(set(r["model"] for r in rows)) == len(rows) == 16
    assert len({(r["n"], r["n0"], r["n1"], r["gains"], r["losses"]) for r in rows}) == 1
    for r in rows:
        n = int(r["n"])
        assert 0 < n == int(item["common"]) <= int(r["available"]) <= int(item["possible"])
        assert n == int(r["n0"]) + int(r["n1"])
        assert n == sum(int(r[k]) for k in ["tp", "tn", "fp", "fn"])
        close((int(r["fp"]) + int(r["fn"])) / n, r["error"])
        close((int(r["n0"]) * float(r["mse0"]) + int(r["n1"]) * float(r["mse1"])) / n, r["mse"])
    loss = {r["model"]: float(r["mse"]) for r in rows}
    close(loss["mega"] - loss["ours"], item["gain"])
    close(float(item["delta0"]) + float(item["delta1"]), item["gain"])
    assert float(item["bad"]) <= min(0, float(item["gain"])) + 1e-12

metrics = "mse mse0 mse1 error auc tss gain_recall loss_recall mean_score detected".split()
for scope, keys in [("project", ["scenario", "project", "model"]), ("overall", ["scenario", "model"])]:
    saved = load(scope)
    grouped = groups(scores, *keys)
    assert len(saved) == len(grouped)
    for row in saved:
        cur = grouped[tuple(row[k] for k in keys)]
        for metric in metrics:
            pm = []
            for rs in groups(cur, "project").values():
                species = groups(rs, "species")
                assert len(species) == 4 and all(len(s) == 2 for s in species.values())
                pm.append(mean(avg(s, metric) for s in species.values()))
            close(mean(pm), row[metric])

# Original equal project weights. Arbitrary within-project dependence.
pairs = [("mega", "ours"), ("mega_native", "ours_native"),
         ("common_annual", "common_window"),
         ("common_annual", "common_selector"), ("common_window", "common_selector"),
         ("ours_annual", "ours"), ("fixed05_mega", "fixed05_ours"),
         ("aligned_annual", "aligned_selector"), ("aligned_annual", "ours"),
         ("markov", "ours"), ("persistence", "ours")]
info = []
for sc in ["static", "replay"]:
    gs = groups([r for r in scores if r["scenario"] == sc], "project", "model")
    aa = groups([r for r in audit if r["scenario"] == sc], "project")
    print(sc, "scored", sum(int(r["common"]) for x in aa.values() for r in x),
          "eligible", sum(int(r["possible"]) for x in aa.values() for r in x))
    for ref, new in pairs:
        a = [avg(gs[j, ref]) for j in projects]
        b = [avg(gs[j, new]) for j in projects]
        y = [u - v for u, v in zip(a, b)]
        g = mean(y)
        sw = 0
        for j in projects:
            sp = groups(gs[j, new], "species")
            sw += sum(avg(rs) > avg(sp[key]) + 1e-10 for key, rs in groups(gs[j, ref], "species").items())
        row = dict(scenario=sc, reference=ref, candidate=new, ref_mse=mean(a), new_mse=mean(b),
                   reduction_pct=100 * g / mean(a), gain=g,
                   wins=sum(x > 1e-10 for x in y), species_wins=sw,
                   lower95=(0.05 * prod(1 + x for x in y)) ** (1 / 3) - 1)
        column = {("mega","ours"): "bad",
                  ("aligned_annual","ours"): "bad_aligned",
                  ("common_annual","common_window"): "bad_window",
                  ("common_annual","common_selector"): "bad_kernel",
                  ("fixed05_mega","fixed05_ours"): "bad_fixed"}.get((ref,new))
        if column:
            bad = [avg(aa[j, ], column) for j in projects]
            q = -mean(bad) / (g - mean(bad)) if g > 0 else 1
            assert 0 <= q <= 1 and q * g + (1 - q) * mean(bad) <= 1e-12
            row.update(adverse=mean(bad), q=q, probability=q ** 3,
                       fixed_lower95=mean(bad) + (0.05 * prod(v - m for v, m in zip(y, bad))) ** (1 / 3))
        info.append(row)
        print(ref, new, round(row["reduction_pct"], 4), row["wins"], row["species_wins"])
risk = root / "atlas-risk.csv"
if "--write" in sys.argv:
    with risk.open("w", newline="", encoding="utf8") as f:
        writer = DictWriter(f, fieldnames=list(info[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(info)
else:
    data = load("risk")
    assert len(data) == len(info)
    for saved, observed in zip(data, info):
        for key, value in observed.items():
            if isinstance(value, str):
                assert saved[key] == value
            else:
                close(saved[key], value)
print("OK: aligned comparisons, audit, confusion matrices, loss identities and risk bounds")
