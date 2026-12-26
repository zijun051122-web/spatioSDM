"""Audit the new cohort CSVs with only Python's standard library.

From the package root:
  python docs/cohort-verify.py
Optional stronger check, streaming the prepared records (no fitted models):
  Rscript --vanilla -e "source('docs/cohort-evaluation.R',encoding='UTF-8'); z=cohort_data('new'); write.csv(z[c('panel','dataset','series','group','year','distance')],stdout(),row.names=FALSE)" | python docs/cohort-verify.py --events -

The split file contains no group-by-year table. The optional check independently
reconstructs all assignments and the Gamma CRPS conditional on the fitted shape.
The envelope scores are aggregated from the archived folds, not refit here.
"""
import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODELS = ("gamma","envelope","spectral","local","peak","transport","exponential","lognormal")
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
    with (ROOT / ("cohort-new-"+suffix+".csv")).open(encoding="utf-8-sig",newline="") as f:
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


def verify_records(f, rows, ranks, test_fold, groups_crossed):
    """Independently rebuild the split, mean, positive mass, and Gamma CRPS."""
    mode = f["mode"]
    timed = mode in ("later","rolling")
    if timed:
        yr = int(f["year"])
        cutoff = int(f["last_year"])
        train = [r for r in rows if int(r["year"])<=cutoff]
        test = [r for r in rows if int(r["year"])==yr]
        common = {r["group"] for r in train} & {r["group"] for r in test}
        if common:
            groups_crossed[mode].add((f["dataset"],f["series"]))
    else:
        def held(r):
            return (ranks[r["group"]]%2==0 if mode=="fixed" else
                    test_fold[r["group"]]==int(f["fold"]))
        train = [r for r in rows if not held(r)]
        test = [r for r in rows if held(r)]
        require(not {r["group"] for r in train}&{r["group"] for r in test}, "group leakage")
    years = sorted({int(r["year"]) for r in train if r["year"]!="NA"})
    for k,val in (("train",len(train)),("test",len(test)),("train_years",len(years)),
                  ("train_groups",len({r["group"] for r in train}))):
        close(f[k],val,k,"events")
    if timed:
        require(years[-1]==cutoff and cutoff<yr, "time leakage")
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
    npos = sum(v>0 for v in x)
    for k,val in (("mean_km",mu),("p",p),("observed",math.fsum(y)/len(y)),
                  ("q",sum(v>0 for v in y)/len(y)),("trust",npos*p/(60+npos*p))):
        close(f[k],val,k,"events")
    k = float(f["shape"])
    cg = 1-math.exp(math.lgamma(k+.5)-math.lgamma(k))/(k*math.sqrt(math.pi))
    def loss(v):
        z = v*p/mu
        m = gamma_pq(k+1,k*z)[0]+z*gamma_pq(k,k*z)[1]
        return v+mu*(p*cg-2*m)
    close(float(f["gamma"])/mu, math.fsum(loss(v) for v in y)/len(y)/mu,
          (f["dataset"],mode,"Gamma/r"), "Gamma/r")


def verify_splits(folds, records):
    src = read("split")
    indexed = groupby(src,KEY)
    fgroups = groupby(folds,KEY)
    require(indexed.keys()==fgroups.keys(),"missing series in split/folds")
    if records is not None:
        require(records.keys()==indexed.keys(),"prepared event series do not match")
    static = {}
    groups_crossed = defaultdict(set)
    totals = Counter()
    for dk, data in groupby(src,KEY[:2]).items():
        shared = len({r["group"] for r in data})<len(data)
        for key, group in groupby(data,KEY).items():
            names = sorted({r["group"] for r in (data if shared else group)},key=str.encode)
            size = {r["group"]:int(r["n"]) for r in group}
            ranks = {r["group"]:int(r["rank"]) for r in group}
            require(len(size)==len(group) and min(size.values())>0,f"bad group in {key}")
            tf = {g:1+(v-1)%min(5,max(ranks.values())) for g,v in ranks.items()}
            for r in group:
                g = r["group"]
                require(names.index(g)+1==ranks[g],f"wrong rank {key}/{g}")
                require(r["training"]==("TRUE" if ranks[g]%2 else "FALSE"),"training flag")
                token = (dk,g)
                value = (ranks[g]%2,tf[g])
                require(static.setdefault(token,value)==value,f"cross-series group split: {token}")
            rows = fgroups[key]
            bymode = {m[0]:a for m,a in groupby(rows,("mode",)).items()}
            require(set(bymode) in ({"fixed","group"},{"fixed","group","later","rolling"}),
                    f"unexpected modes {key}")
            if records is not None:
                sample = records[key]
                require(Counter(r["group"] for r in sample)==size, f"group size {key}")
                timed = all(r["year"]!="NA" for r in sample)
                years = sorted({int(r["year"]) for r in sample}) if timed else []
                require(("later" in bymode)==(len(years)>1),f"year eligibility {key}")
                for r in rows:
                    verify_records(r,sample,ranks,tf,groups_crossed)
            for mode in ("fixed","group"):
                parts = bymode[mode]
                expected = {1} if mode=="fixed" else set(tf.values())
                require(len(parts)==len(expected) and {int(v["fold"]) for v in parts}==expected,
                        f"missing or duplicate folds {key}")
                for v in parts:
                    require(v["last_year"]==v["year"]=="NA",f"unexpected year {key}")
                    hold = {g for g in size if (ranks[g]%2==0 if mode=="fixed"
                                                 else tf[g]==int(v["fold"]))}
                    n = sum(size[g] for g in hold)
                    require(0<n<sum(size.values()) and int(v["test"])==n and
                            int(v["train"])==sum(size.values())-n and
                            int(v["train_groups"])==len(size)-len(hold),f"bad partition {key}")
                    totals[mode,"train"] += int(v["train"])
            if "later" not in bymode:
                continue
            late = sorted(bymode["later"],key=lambda r:int(r["year"]))
            roll = sorted(bymode["rolling"],key=lambda r:int(r["year"]))
            anchor = late[0]
            n = int(anchor["train"])
            totals["later","train"] += n
            ny = int(anchor["train_years"])
            prev = int(anchor["last_year"])
            require(len(late)==len(roll) and ny==2*(ny+len(late))//3, f"wrong year split {key}")
            if records is not None:
                require(prev==years[ny-1] and [int(r["year"]) for r in late]==years[ny:],
                        f"calendar split {key}")
            for i,(a,b) in enumerate(zip(late,roll)):
                year = int(a["year"])
                require(int(a["fold"])==1 and int(b["fold"])==year==int(b["year"]) and
                        year>prev==int(b["last_year"]) and int(b["train_years"])==ny+i and
                        int(b["train"])==n and int(b["test"])==int(a["test"]),
                        f"rolling partition {key} {year}")
                constants = ("train","train_groups","train_years","last_year","mean_km",
                             "p","shape","ne","trust","cost","harm","lower")
                for k in constants:
                    close(a[k], anchor[k], f"frozen {key} {year} {k}")
                for k in ("q","observed")+(constants+MODELS if i==0 else ()):
                    close(a[k], b[k], f"rolling {key} {year} {k}")
                totals["rolling","train"] += n
                n += int(b["test"])
                prev = year
            require(n==sum(size.values()),f"missing future records {key}")
    print(f"Split: {sum(int(r['n']) for r in src)} records, {len(src)} series-group rows, "
          f"{len(static)} study-group keys; {len(folds)} score rows")
    for mode in ("fixed","group","later","rolling"):
        z = [f for f in folds if f["mode"]==mode]
        msg = (f"{mode}: studies={len(groupby(z,KEY[:2]))} series={len(groupby(z,KEY))} "
               f"train={totals[mode,'train']} test={sum(int(f['test']) for f in z)}")
        if mode in ("group","rolling"):
            msg += " (train counts include refits)"
        if mode in ("later","rolling"):
            msg += (f" study-years={len(groupby(z,('dataset','year')))} "
                    f"series-years={len(z)} calendar-years={len({f['year'] for f in z})}")
            if records is not None:
                msg += f" series_with_groups_across_time={len(groups_crossed[mode])}"
        print(msg)
    if records is None:
        print("No --events: year-level checks use fold counts only; original membership unverified.")
    else:
        print(f"Prepared records matched; max event error {ERROR['events']:.3g}, "
              f"max Gamma/r error {ERROR['Gamma/r']:.3g} (archived shape).")


def verify_scores(folds):
    for r in folds:
        avg = float(r["mean_km"])
        trust, harm, low = (float(r[k]) for k in ("trust","harm","lower"))
        gain = (float(r["gamma"])-float(r["envelope"]))/avg
        close(gain,float(r["linear"])-float(r["cost"]),"linear - cost")
        require(avg>0 and 0<=trust<=1 and float(r["cost"])>=-EPS and
                -EPS<=harm<=.08*trust+EPS and gain>=low-EPS and low>=-harm-2*EPS,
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
        ser[key] = {"n":n, **{k:weighted(k) for k in MODELS+("linear","cost")},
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
                "n":sum(r["n"] for r in items),"studies":len(items),"avg":avg[m],
                "gain":1-avg[m]/avg["gamma"], "vs_env":1-avg["envelope"]/avg[m],
                "wins":sum(r["gamma"]-r[m]>EPS for r in items),
                "ties":sum(abs(r["gamma"]-r[m])<=EPS for r in items),
                "env_wins":sum(r[m]-r["envelope"]>EPS for r in items),
                "cv":math.fsum(r["cv_"+m] for r in items)/len(items)}
    compare("summary",("panel","mode","model"),result)
    for mode in ("fixed","group","later","rolling"):
        g = result["all",mode,"gamma"]
        e = result["all",mode,"envelope"]
        print(f"{mode}: Gamma={g['avg']:.10f} envelope={e['avg']:.10f} "
              f"gain={e['gain']:.7%} wins={e['wins']}/{e['studies']} cv={e['cv']:.7%}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events",help="CSV of prepared records; use '-' for standard input")
    args = parser.parse_args()
    records = None
    if args.events:
        source = sys.stdin if args.events=="-" else open(args.events,encoding="utf-8-sig",newline="")
        try:
            records = groupby(csv.DictReader(source),KEY)
        finally:
            if source is not sys.stdin:
                source.close()
    folds = read("folds")
    verify_splits(folds,records)
    verify_scores(folds)
    print("PASS: assignments, score identities and all eight nested score summaries.")


if __name__=="__main__":
    main()
