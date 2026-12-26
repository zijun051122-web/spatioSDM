"""Audit the fresh shoulder CSVs with only Python's standard library.

From the package root:
  python docs/shoulder-verify.py
Optional stronger check, streaming the prepared records (no fitted models):
  Rscript --vanilla -e "source('docs/shoulder-evaluation.R',encoding='UTF-8'); z=shoulder_data('fresh'); write.csv(z[c('panel','dataset','series','group','year','distance')],stdout(),row.names=FALSE)" | python docs/shoulder-verify.py --events -

Split audits use series-by-group-by-year counts. The optional check also verifies
the original counts, exponential CRPS and Gamma CRPS conditional on the archived
shape. Other scores and six P50-P90 band contributions are aggregated from folds.
"""
import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PANEL = "fresh"
MODES = ("fixed","group","later","rolling","both")
BANDS = tuple("band_"+m for m in ("shoulder","flat","no_focus","envelope","spectral","local"))
MODELS = ("shoulder","flat","no_focus","gamma","envelope","spectral","local","peak","transport","exponential","lognormal")
KEY = ("panel","dataset","series")
EPS = 1e-10
ERROR = defaultdict(float)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(actual, expected, name, stage="arithmetic"):
    x, y = float(actual), float(expected)
    err = abs(x-y)
    require(math.isfinite(x) and math.isfinite(y) and
            err <= 2e-10*max(1, abs(y)), f"{name}: {x} != {y}")
    ERROR[stage] = max(ERROR[stage], err)


def read(suffix):
    with (ROOT / ("shoulder-" + PANEL + "-"+suffix+".csv")).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def groupby(rows, fields):
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in fields)].append(r)
    return dict(out)


def compare(table, keys, predictions):
    obs = groupby(read(table), keys)
    require(obs.keys()==predictions.keys(), f"{table} key mismatch: {obs.keys()^predictions.keys()}")
    for key, expected in predictions.items():
        require(len(obs[key])==1, f"{table} duplicate {key}")
        row = obs[key][0]
        require(set(row)==set(keys)|set(expected), f"{table} unexpected fields")
        for k, v in expected.items():
            if v == "NA":
                require(row[k]=="NA",f"{table} {key} {k} unexpected value")
                continue
            close(row[k], v, f"{table} {key} {k}", table)
    print(f"{table}: {len(obs)} rows, max absolute error {ERROR[table]:.3g}")


def gamma_pq(a, x):
    """Regularized lower and upper incomplete Gamma by series/continued fraction."""
    if x==0:
        return 0.0, 1.0
    scale = math.exp(a*math.log(x)-x-math.lgamma(a))
    if x<a+1:
        term = total = 1/a
        for i in range(1,10000):
            term *= x/(a+i)
            total += term
            if term<2e-16*total:
                return scale*total, 1-scale*total
    else:
        b, c = x+1-a, 1e300
        d = h = 1/b
        for i in range(1,10000):
            b += 2
            t = i*(a-i)
            c = b+t/c
            d = 1/(b+t*d)
            ratio = d*c
            h *= ratio
            if abs(1-ratio)<4e-16:
                return 1-scale*h, scale*h
    raise ArithmeticError("Incomplete gamma did not converge")


def verify_records(f, train, test, years, timed):
    mode = f["mode"]
    weights = [1/len(train)]*len(train)
    if timed and len(years)>1:
        decay = [2**((years.index(int(r["year"]))+1-len(years))/max(2, math.sqrt(len(years))))
                 for r in train]
        total = math.fsum(decay)
        weights = [(a+b/total)/2 for a,b in zip(weights,decay)]
    x = [float(r["distance"]) for r in train]
    y = [float(r["distance"]) for r in test]
    mu = math.fsum(w*v for w,v in zip(weights,x))
    p = math.fsum(w for w,v in zip(weights,x) if v>0)
    unit = "year" if timed and len(years)>1 else "group"
    mass = Counter()
    for r, w in zip(train,weights):
        mass[r[unit]] += w
    ne = 1/math.fsum(w*w for w in mass.values())
    for k,val in (("mean_km",mu),("p",p),("observed",math.fsum(y)/len(y)),
                  ("q",sum(v>0 for v in y)/len(y)),("ne",ne)):
        close(f[k],val,k,"events")
    k = float(f["shape"])
    cg = 1-math.exp(math.lgamma(k+.5)-math.lgamma(k))/(k*math.sqrt(math.pi))
    def loss(v):
        z = v*p/mu
        m = gamma_pq(k+1,k*z)[0]+z*gamma_pq(k,k*z)[1]
        return v+mu*(p*cg-2*m)
    close(float(f["gamma"])/mu, math.fsum(loss(v) for v in y)/len(y)/mu,
          (f["dataset"],mode,"Gamma/r"), "Gamma/r")
    # Zero mass 1-p, positive exponential mean mu/p. Integrate squared
    # survival, then subtract twice the integral up to the realized distance.
    exp_loss = math.fsum(v/mu+p/2+2*math.expm1(-v*p/mu) for v in y)/len(y)
    close(float(f["exponential"])/mu, exp_loss,
          (f["dataset"],mode,"exponential/r"), "exponential/r")


CELL = ("dataset","series","group","year")


def cases(rows,label):
    def hold(mode, fold, held):
        return mode, fold, [r for r in rows if not held(r)], [r for r in rows if held(r)]
    yield hold("fixed",1,lambda r: r["rank"]%2==0)
    for i in sorted({r["cv"] for r in rows}):
        yield hold("group",i,lambda r: r["cv"]==i)
    rows = [r for r in rows if r["year"]]
    years = sorted({r["year"] for r in rows})
    if len(years)<2:
        print("Ineligible for timed modes:", label, "known years:",years)
        return
    future = years[2*len(years)//3:]
    _, _, x, y = hold("later",1,lambda r: r["year"]>=future[0])
    yield "later", 1, x, y
    even = [r for r in y if r["rank"]%2==0]
    absent = set(future)-{r["year"] for r in even}
    if absent:
        print("No both-mode test rows:",label,sorted(absent))
    yield "both", 1, [r for r in x if r["rank"]%2], even
    for i in future:
        yield "rolling", i, [r for r in rows if r["year"]<i], [r for r in y if r["year"]==i]


def verify_splits(folds, records):
    src = read("split")
    for r in src:
        for name in ("year","rank","n"):
            r[name] = int(r[name])
        require(r["n"]>0,"empty group/year")
    counts = {tuple(r[k] for k in CELL):r["n"] for r in src}
    require(len(src)==len(counts),"duplicate split cell")
    if records is not None:
        for r in records:
            r["year"] = 0 if r["year"]=="NA" else int(r["year"])
            require(0<=float(r["distance"])<math.inf,"bad distance")
        events = groupby(records,CELL)
        require({k:len(v) for k,v in events.items()}==counts,"prepared group-year counts")
        def expand(rows):
            return [v for r in rows for v in events[tuple(r[k] for k in CELL)]]
    index = groupby(folds,KEY[1:]+("mode","fold","year"))
    require(len(index)==len(folds),"duplicate fold/year")
    static = {}
    totals = Counter()
    for dk, data in groupby(src,("dataset",)).items():
        common = len(groupby(data,("series","group")))>len(groupby(data,("group",)))
        for key, rows in groupby(data,KEY[1:]).items():
            names = sorted({r["group"] for r in (data if common else rows)},key=str.encode)
            ranks = {g:i+1 for i,g in enumerate(names)}
            nf = min(5,max(r["rank"] for r in rows))
            for r in rows:
                g = r["group"]
                require(ranks[g]==r["rank"],f"wrong rank {key}/{g}")
                r["cv"] = 1+(r["rank"]-1)%nf
                val = (r["rank"]%2, r["cv"])
                require(static.setdefault((dk,g),val)==val,f"inconsistent group {dk}/{g}")
            for mode,i,x,y in cases(rows,key):
                timed = mode not in ("fixed","group")
                tag = key+(mode,str(i))
                if not x or not y:
                    print("Skipped:",tag,"empty train" if not x else "empty test")
                    continue
                if records is not None:
                    train = expand(x)
                    if not any(float(r["distance"])>0 for r in train):
                        print("Skipped:",tag,"all-zero training")
                        continue
                years = sorted({r["year"] for r in x if r["year"]})
                groups = {r["group"] for r in x}
                if timed:
                    require(years[-1]<min(r["year"] for r in y),"time leakage")
                sets = groupby(y,("year",)) if timed else {("NA",):y}
                anchor = None
                for (year,), rows_y in sets.items():
                    cell = tag+(str(year),)
                    require(cell in index,f"missing score {cell}; check all-zero training with --events")
                    f = index.pop(cell)[0]
                    shared = sum(r["n"] for r in rows_y if r["group"] in groups)
                    require(not shared or mode in ("later","rolling"),"group leakage")
                    expected = dict(train=sum(r["n"] for r in x),test=sum(r["n"] for r in rows_y),
                                    train_groups=len(groups),train_years=len(years),shared=shared,
                                    last_year=years[-1] if timed else "NA")
                    for k,v in expected.items():
                        require(f[k]==str(v),f"{cell}: {k} {f[k]} != {v}")
                    if anchor:
                        for k in ("mean_km","p","shape","ne","width","trust","cost","harm","lower"):
                            close(f[k],anchor[k],f"frozen {cell} {k}")
                    anchor = f
                    if records is not None:
                        test = expand(rows_y)
                        require(all(r["panel"]==f["panel"] for r in train+test),"panel mismatch")
                        verify_records(f,train,test,years,timed)
                totals[mode] += sum(r["n"] for r in x)
    require(not index,f"unmatched scores: {list(index)[:5]}")
    un = sum(r["n"] for r in src if not r["year"])
    later = groupby([r for r in folds if r["mode"]=="later"],KEY)
    rolling = groupby([r for r in folds if r["mode"]=="rolling"],KEY)
    for key in later.keys() & rolling.keys():
        first = lambda rows: min(rows,key=lambda r:int(r["year"]))
        a,b = first(later[key]),first(rolling[key])
        if a["year"]==b["year"]:
            for k in MODELS+BANDS:
                close(a[k],b[k],f"initial forecast consistency: {key} {k}")
    print(f"Split: {sum(counts.values())} records ({un} undated), {len(counts)} cells, "
          f"{len(static)} study-group keys; {len(folds)} score rows")
    for mode in MODES:
        z = [f for f in folds if f["mode"]==mode]
        print(f"{mode}: studies={len(groupby(z,KEY[:2]))} series={len(groupby(z,KEY))} "
              f"train incl. refits={totals[mode]} test={sum(int(f['test']) for f in z)} "
              f"shared test rows={sum(int(f['shared']) for f in z)}")
    if records is not None:
        print(f"Prepared records matched; max event error {ERROR['events']:.3g}, "
              f"max Gamma/r error {ERROR['Gamma/r']:.3g} (archived shape), "
              f"max exponential/r error {ERROR['exponential/r']:.3g}.")


def verify_scores(folds):
    for r in folds:
        avg = float(r["mean_km"])
        trust, harm, low = (float(r[k]) for k in ("trust","harm","lower"))
        gain = (float(r["gamma"])-float(r["shoulder"]))/avg
        close(gain,float(r["linear"])-float(r["cost"]),"linear - cost")
        require(avg>0 and 0<=trust<=1 and float(r["cost"])>=-EPS and
                -EPS<=harm<=.08+EPS and gain>=float(r['observed_min'])-EPS and
                float(r['observed_min'])>=low-EPS and low>=-harm-1e-8 and
                float(r['width']) in (.25,.75,1.5,2.5),
                "score bounds")
        require(all(math.isfinite(float(r[k])) and float(r[k])>=-EPS for k in MODELS),
                "invalid score")
    ser = {}
    for key,rows in groupby(folds,KEY+("mode",)).items():
        n = sum(int(r["test"]) for r in rows)
        w = [int(r["test"]) if key[-1]=="group" else 1 for r in rows]
        def weighted(k):
            return math.fsum(a*float(r[k])/(float(r["mean_km"]) if k in MODELS else 1)
                             for a,r in zip(w,rows))/sum(w)
        raw = {k:math.fsum(int(r["test"])*float(r[k]) for r in rows) for k in MODELS}
        ser[key] = {"n":n, **{k:weighted(k) for k in MODELS+("linear","cost","observed_min")+BANDS},
                    **{"cv_"+m:1-raw[m]/raw["gamma"] for m in MODELS}}
    compare("series",KEY+("mode",),ser)
    bystudy = defaultdict(list)
    for (panel,dataset,_,mode),r in ser.items():
        bystudy[panel,dataset,mode].append(r)
    studies = {}
    pool = defaultdict(list)
    for key,items in bystudy.items():
        s = {m:math.fsum(v[m] for v in items)/len(items) for m in items[0]}
        s["n"] = sum(v["n"] for v in items)
        studies[key] = s
        pool[key[0],key[2]].append(s)
        pool["all",key[2]].append(s)
    compare("studies",("panel","dataset","mode"),studies)
    result = {}
    for (panel,mode),items in pool.items():
        avg = {m:math.fsum(v[m] for v in items)/len(items) for m in MODELS}
        for m in MODELS:
            result[panel,mode,m] = {
                "mid":(math.fsum(r["band_"+m] for r in items)/len(items)/avg["gamma"]
                       if "band_"+m in BANDS else "NA"),
                "n":sum(r["n"] for r in items),"studies":len(items),"avg":avg[m],
                "gain":1-avg[m]/avg["gamma"], "vs_new":1-avg["shoulder"]/avg[m],
                "wins":sum(r["gamma"]-r[m]>EPS for r in items),
                "ties":sum(abs(r["gamma"]-r[m])<=EPS for r in items),
                "new_wins":sum(r[m]-r["shoulder"]>EPS for r in items),
                "cv":math.fsum(r["cv_"+m] for r in items)/len(items)}
    compare("summary",("panel","mode","model"),result)
    for mode in MODES:
        g = result["all",mode,"gamma"]
        e = result["all",mode,"shoulder"]
        print(f"{mode}: Gamma={g['avg']:.10f} shoulder={e['avg']:.10f} "
              f"gain={e['gain']:.7%} mid={e['mid']:.7%} wins={e['wins']}/{e['studies']} cv={e['cv']:.7%}")


def main():
    global PANEL
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel",choices=("fresh","neon"),default="fresh")
    parser.add_argument("--events",help="CSV of prepared records; use '-' for standard input")
    args = parser.parse_args()
    PANEL = args.panel
    records = None
    if args.events:
        source = sys.stdin if args.events=="-" else open(args.events,encoding="utf-8-sig",newline="")
        try:
            records = list(csv.DictReader(source))
        finally:
            if source is not sys.stdin:
                source.close()
    folds = read("folds")
    verify_splits(folds,records)
    verify_scores(folds)
    print("PASS: assignments, score identities and all eleven nested score summaries and archived bands.")


if __name__=="__main__":
    main()
