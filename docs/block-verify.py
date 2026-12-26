"""Independent aggregation and direct-product inversion, Python stdlib only."""
from pathlib import Path
from csv import DictReader,DictWriter
from statistics import mean
from math import prod, isclose
from collections import defaultdict,Counter
from hashlib import sha256
root=Path(__file__).resolve().parent
def read(path):
    with (root/path).open(encoding="utf-8-sig") as f:
        return list(DictReader(f))
def check(x,y):
    assert isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-9),(x,y)
assert sha256((root.parent/"R"/"block_kernel.R").read_bytes()).hexdigest().upper() in (root/"block-design.md").read_text(encoding="utf-8")
v=read("block-field-folds.csv")+read("block-gps-folds.csv")
gps=read("block-gps/manifest.csv")
kept={x['dataset']:x for x in gps if x["status"]=="included" and x["study"] not in ("49520609","300222057")}
assert len(kept)==40 and sum(int(x["steps"]) for x in kept.values())==8821
clusters={x["dataset"]:x["cluster"] for x in read("block-clusters.csv")}
assert len(kept.keys()-clusters.keys())==0
for x in kept.values():
    for y in kept.values():
        if any(set(x[k].split("|")) & set(y[k].split("|")) for k in ("author","species_used")):
            assert clusters[x["dataset"]]==clusters[y["dataset"]]
out=[]
for mode in ("fixed","later"):
    a=[r for r in v if r["mode"]==mode]
    if mode=="later":
        assert all(int(r["cutoff"])<int(r["test_year"]) for r in a)
    assert sum(int(r['test']) for r in a)==(6090 if mode=="fixed" else 4667)
    assert sum({(r["dataset"],r["series"]):int(r["train"]) for r in a}.values())==(5912 if mode=="fixed" else 5117)
    for model,B in (("peak",.0002),("spectral",.08)):
        by_series=defaultdict(list)
        for r in a:
            x=(float(r["gamma"])-float(r[model]))/float(r["mean_km"])
            assert x>=-B-1e-8
            by_series[(r["dataset"],r["series"])].append(x)
        by_study=defaultdict(list)
        for (key,series),x in by_series.items():
            by_study[key].append(mean(x))
        assert len(by_study)==(49 if mode=="fixed" else 37)
        for layer in ("all","cluster","size_weighted"):
            groups=defaultdict(list)
            for key,x in by_study.items():
                groups[key if layer=="all" else clusters[key]].append(mean(x))
            sizes=[len(x) if layer=="size_weighted" else 1 for x in groups.values()]
            # For weighted clusters, Y_j = m n_j X_j / N. Then the mean
            # of Y is the equal-study mean and Y has a new universal floor.
            x=[mean(t)*len(sizes)*n/sum(sizes) for t,n in zip(groups.values(),sizes)]
            b=(B+1e-8)*len(sizes)*max(sizes)/sum(sizes)
            def e(t):
                return mean(prod((b+c*u)/(b+c*t) for u in x) for c in [.1,.25,.5,.75,.95])
            left,right=-b,mean(x)
            for j in range(70):
                mid=(left+right)/2
                if e(mid)>=80:left=mid
                else:right=mid
            if layer!="size_weighted":
                ref,=[r for r in read("block-inference.csv") if r["model"]==model and r["mode"]==mode and r["layer"]==layer]
                check(ref["gain"],mean(x));check(ref["lower"],left);check(ref["e"],e(0))
            out.append(dict(mode=mode,model=model,layer=layer,blocks=len(x),largest=max(sizes),
                            gain=mean(x),floor=-b,e=e(0),lower=left))
with (root/"block-verify.csv").open("w",encoding="utf-8",newline="") as f:
    w=DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
print("Verified study and cluster means and bounds.")
for x in out:
    if x["layer"]=="size_weighted":print(x)
