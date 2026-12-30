"""Independently reconstruct every paired risk from the released fold table.

Uses only the Python standard library. Windows, macOS and Linux are supported.
The audit uses the same rows for both methods and averages levels separately.
"""
from collections import defaultdict
import csv
import gzip
import math
from pathlib import Path
from statistics import fmean
import sys

METRICS = ("brier", "count_mse", "log_count_mse", "retained_mse", "recruit_mse")


def numeric(value):
    return float(value) if value else None


def table(folder, name):
    with (folder / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def load(folder):
    subsets = {}
    for name, prefix in (("neon", "official"), ("replication", "replication"), ("points", "points")):
        if (folder / (prefix + "-diagnostics.csv")).exists():
            subsets[name] = {(r["project"], r["taxon"]) for r in table(folder, prefix + "-diagnostics")
                             if r["branch"] == "drmr" and r["retained"] == "TRUE"
                             and r["reliable"] == "TRUE"}
    shared, point_overlap = set(), set()
    if (folder / "overlap.csv").exists():
        shared = {r["id"] for r in table(folder, "overlap") if r["other_source"] != "points"}
        point_overlap = {r["id"] for r in table(folder, "overlap") if r["source"] == "points"}
    programmes = defaultdict(dict)
    with gzip.open(folder / "fold-scores.csv.gz", "rt", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            study = r["study"]
            key = (r["project"], r["taxon"], r["fold"], int(r["horizon"]), r["zone"])
            info = (r["id"], r["origin"], r["lag"], r["year"], r["n"], r["positive"], r["cluster"])
            existing, scores = programmes[study].setdefault(key, (info, {}))
            if existing != info or r["model"] in scores or int(r["n"]) <= 0:
                raise ValueError(("Mismatched or duplicate evaluation row", study, key))
            scores[r["model"]] = tuple(numeric(r[x]) for x in METRICS)
            if study in subsets and key[:2] in subsets[study]:
                programmes[study + "_converged"][key] = (info, scores)
            if study == "replication" and r["id"] not in shared:
                programmes["replication_distinct"][key] = (info, scores)
            if study == "points" and r["id"] not in point_overlap:
                programmes["points_distinct"][key] = (info, scores)
    return programmes


def aggregate(rows, zone, metric, new, other):
    folds = defaultdict(list)
    for (project, taxon, fold, _, area), (_, values) in rows.items():
        if area != zone or new not in values or other not in values:
            continue
        a, b = values[new][metric], values[other][metric]
        if a is not None and b is not None:
            folds[project, taxon, fold].append((a, b))

    def pair(v):
        return tuple(fmean(column) for column in zip(*v))

    tasks = defaultdict(list)
    for (project, taxon, _), terms in folds.items():
        tasks[project, taxon].append(pair(terms))
    projects = defaultdict(list)
    for (project, _), splits in tasks.items():
        projects[project].append(pair(splits))
    pairs = [pair(taxa) for taxa in projects.values()]
    if not pairs:
        raise ValueError(("No paired risk", zone, metric, new, other))
    a, b = pair(pairs)
    gains = sorted(y-x for x, y in pairs)
    return dict(risk=a, reference=b, improvement=b-a, tasks=len(tasks), units=len(projects),
                relative_pct=100*(b-a)/b if b else None,
                min_after_drop=fmean(gains[:-1]) if len(gains) > 1 else None)


def verify(folder, data):
    n = 0
    for row in table(folder, "paired"):
        actual = aggregate(data[row["study"]], row["zone"], METRICS.index(row["metric"]),
                           row["challenger"], row["model"])
        for key, value in actual.items():
            target = numeric(row[key])
            if target is None and value is None:
                continue
            if value is None or target is None or not math.isclose(
                    value, target, rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError((row, key, target, value))
        n += 1
    # The two official branches and archived primary experiment must
    # both be present in the final release. No additional independent
    # studies are inferred from number of tasks or held-out periods.
    for name, cases in (("main", 111), ("neon", 64), ("replication", 14),
                        ("replication_distinct", 8), ("points", 18),
                        ("points_distinct", 6), ("midwest", 66)):
        if len({key[:2] for key in data[name]}) != cases:
            raise ValueError(("Unexpected coverage", name))
    if not n or not all(r["pass"] == "TRUE" for r in table(folder, "audit")):
        raise ValueError("Missing comparisons or failed R checks")
    print(f"Verified {n} paired risks, project weights and leave-one-out means.")


if __name__ == "__main__":
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("tables")
    verify(source, load(source))
