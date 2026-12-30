"""Run the full comparison sequentially in a separate working directory.

The original archives and external packages have their own access conditions.
See reproduce.md for checkpoints, dependencies and archive identifiers.
"""
from argparse import ArgumentParser
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
repo = here.parents[1]
cli = ArgumentParser(description=__doc__)
cli.add_argument("directory", type=Path, help="External directory for inputs, forecasts, and tables")
cli.add_argument("--rscript", default="Rscript", help="Path to Rscript if not on PATH")
cli.add_argument("--list", action="store_true", help="Show all stages without running them")
cli.add_argument("--start", help="Resume at this stage, keeping matching caches")
cli.add_argument("--end", help="Stop after this stage")
args = cli.parse_args()
root = args.directory.resolve()
env = dict(os.environ, PYTHON=sys.executable)
tables = root / "tables"
archive = Path(env.get("BIOTIME_CACHE", str(root / "data"))).resolve()
jobs = {}


def r(name, script, *params):
    jobs[name] = [args.rscript, "--vanilla", str(here / (script + ".R")), str(root), *params]


def py(name, script, *params):
    jobs[name] = [sys.executable, str(here / (script + ".py")), *map(str, params)]


for phase in ("prepare", "main", "first", "other", "geo", "mrangr", "drmr", "neon"):
    r(phase, "run", phase)
for phase in ("main", "other", "neon"):
    r("extend-" + phase, "extend", phase)
r("stages", "projections")
r("wood", "wood")
py("inputs", "tree_inputs", root)
r("tree", "run", "tree")
py("records", "records", root)
r("zurich", "zurich")
py("north", "fia", root)
r("fia", "inventory", "fia")
r("replay", "inventory", "replay")
for phase in ("south", "midwest"):
    py("input-" + phase, "fia", root, "--" + phase)
    r(phase, "inventory", phase)
for phase in ("prepare", "geo", "mrangr", "drmr", "score"):
    r("rep-" + phase, "replicate", phase)
for phase in ("prepare", "drmr", "score"):
    r("points-" + phase, "replicate", phase, "--points")
r("open", "open")
r("overlap", "overlap")
r("turnover", "turnover")
r("report", "run", "report")
r("audit", "run", "audit")
py("credit", "credit", root, archive)
py("check", "check_tables", tables)
py("limits", "joint_limits", tables)
py("explore", "explore", tables, root / "report.html")

names = list(jobs)
if args.list:
    for name in names:
        print(name, subprocess.list2cmdline(jobs[name]))
    sys.exit()
if root == repo or repo in root.parents:
    cli.error("Keep raw records and simulation output outside the source repository.")
if any(k and k not in jobs for k in (args.start, args.end)):
    cli.error("Unrecognised stage. Use --list for stage names.")
start = names.index(args.start) if args.start else 0
end = names.index(args.end) if args.end else len(jobs)-1
if start > end:
    cli.error("Start must precede the end of the requested range.")
root.mkdir(parents=True, exist_ok=True)
for name in names[start:end+1]:
    print("Running", name, flush=True)
    subprocess.run(jobs[name], env=env, cwd=repo, check=True)
