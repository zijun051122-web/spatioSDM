"""Run with Python 3, pandas and NumPy. Reads only the published aggregates."""
from pathlib import Path
import math
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
key = ["project", "species"]
cell = key + ["scenario", "year"]
d, a, k, f, eq, old = [pd.read_csv(HERE / (s+".csv")) for s in (
    "relay-scores", "relay-audit", "relay-kernels", "relay-folds", "relay-equal", "atlas-scores")]


def close(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def save(rows, name):
    pd.DataFrame(rows).to_csv(HERE / ("relay-"+name+".csv"), index=False,
                              float_format="%.12g", lineterminator="\n")


assert len(d) == 4600 and len(a) == 184 and len(k) == 46 and len(eq) == 920
assert not a.duplicated(cell).any() and not k.duplicated(key).any()
assert d.groupby(key).size().eq(100).all() and set(d.horizon) == {1, 2}
assert a.groupby(key + ["scenario"]).size().eq(2).all()
for table, count in [(d, 25), (eq, 5)]:
    assert not table.duplicated(cell+["model"]).any()
    assert table.groupby(cell).size().eq(count).all() and table.model.nunique() == count
    chk = table.merge(a, on=cell, validate="many_to_one")
    assert len(chk) == len(table) and (chk.n == chk.common).all()
    assert table.mse.between(0, 1).all()
assert (a.possible == a.common).all() and (d.available == d.n).all()
assert (a.binary_diff == 0).all()
close(d.n, d.n0+d.n1)
close(d.n, d.tp+d.tn+d.fp+d.fn)
close(d.error, (d.fp+d.fn)/d.n)
close(d.mse, (d.mse0.fillna(0)*d.n0+d.mse1.fillna(0)*d.n1)/d.n)
m = d.pivot(index=cell, columns="model", values="mse")
b = a.set_index(cell).loc[m.index]
close(m.mega-m.relay, b.gain)
close(b.gain, b.delta0+b.delta1)
for df, refs in [(eq, {"mega": "mega", "relay": "relay"}),
                 (old, {"mega": "mega", "ours": "previous", "mega_native": "mega_native"})]:
    for label, model in refs.items():
        check = df[df.model == label].set_index(cell)
        assert len(check) == (184 if df is eq else 48)
        close(check.mse, m.loc[check.index, model])
# Verify forward eligibility and recompute the minimizer from the archived moments.
assert not k.fallback.any()
assert not f.duplicated(key+["origin", "step", "kernel"]).any()
assert (f.year > f.origin).all() and (f.n > 0).all()
assert f.groupby(key+["origin", "step"]).kernel.nunique().eq(4).all()
close(f.constrained, f.free+2*f.cross+f.square)
cv = []
for s, h in f.groupby(key):
    row = k.set_index(key).loc[s]
    assert h.year.max() <= row.base and h.origin.nunique() == row.folds
    assert set(h.kernel) == {"window", "annual", "broad", "narrow"}
    results = {}
    for kernel in ("window", "annual", "broad", "narrow"):
        v = h[h.kernel == kernel]
        assert v.groupby("origin").size().eq(v.groupby("origin").steps.first()).all()
        x, y, z = np.average(v[["free", "cross", "square"]], axis=0, weights=1/v.steps)
        weight = np.clip(-y/z, 0, 1) if z > 0 else 0.0
        results[kernel] = (x+2*weight*y+weight**2*z, weight)
    loss, weight = results[row["shape"]]
    close(weight, row.weight, 1e-9)
    close(loss, min(v[0] for v in results.values()))
    cv.append(dict(project=s[0], species=s[1], cv_mse=loss, window=results["window"][0],
                   cv_improvement=results["window"][0]-loss, selected=row["shape"],
                   weight=row.weight, origins=row.folds, pairs=h[h.kernel == "window"].n.sum()))
save(cv, "selection")
adapt = pd.read_csv(HERE / "relay-retention.csv")
assert len(adapt) == 552 and not adapt.duplicated(cell+["model"]).any()
assert set(adapt.model) == {"adaptive", "window_auto", "off_tuned"}
check = adapt.merge(a, on=cell, validate="many_to_one")
assert len(check) == len(adapt) and (check.n == check.common).all()
for name in ["persistence", "kernel", "weight", "cv"]:
    assert adapt.groupby(key+["model"])[name].nunique().eq(1).all()
choice = adapt.pivot(index=cell, columns="model", values="cv")
assert (choice.adaptive <= choice[["window_auto", "off_tuned"]].min(axis=1)+1e-12).all()
original = adapt[adapt.model == "adaptive"].merge(pd.DataFrame(cv), on=key)
assert (original.cv <= original.cv_mse+1e-12).all()
explore = []
# Original weights. First average horizons within each species, then species
# within projects. A metric with undefined cells is described on available cells.
metrics = ["mse", "mse0", "mse1", "error", "auc", "tss", "gain_recall", "loss_recall"]
project = []
overall = []
risk = []
merge = {"Phoenix":"Arizona", "Ponderosa":"Arizona", "Hertta":"FI",
         "FinnWBC":"FI", "UKBBS":"GB", "NFPD":"GB"}
shared = {**merge, "BBS_CO": "Arizona",
          **dict.fromkeys(["FinnWBC", "Hertta", "Hokkaido", "NFPD", "UKBBS"], "linked")}
controls = dict(mega="bad", window_tuned="bad_window", no_space="bad_no_space",
                markov="bad_markov", site_mean="bad_site")


def inference(gains, worst, groups, meta):
    # A cluster's contribution is a SUM of its members' original weights.
    j = len(gains)
    df = pd.DataFrame({"gain": gains/j, "bad": worst/j, "weight": 1/j})
    df = df.groupby([groups.get(x, x) for x in gains.index]).sum()
    n = len(df)
    obs = df.gain.sum()
    floor = df.bad.sum()
    excess = np.maximum(0, (df.gain-df.bad).to_numpy())
    assert (df.gain >= df.bad-1e-12).all() and df.bad.max() <= 1e-12

    def bound(y, lower):
        if min(y) <= 0:
            return lower
        return lower+n*math.exp((math.log(.05)+np.log(y).sum())/n)

    # Weighted, heterogeneous null with the largest probability of reproducing
    # the archive among independent two-point mixtures with these extremes.
    uniform = 1 if obs <= 0 else -floor/(obs-floor)
    probs = np.ones(n)
    if obs > 0:
        lo, hi = 0., excess.max()
        for _ in range(100):
            mid = (lo+hi)/2
            if np.minimum(excess, mid).sum() > -floor:
                hi = mid
            else:
                lo = mid
        probs[excess > 0] = np.minimum(1, lo/excess[excess > 0])
        close(floor+np.dot(probs, excess), 0)
    assert np.prod(probs)+1e-10 >= uniform**n
    return dict(**meta, clusters=n, gain=obs, worst=floor,
                unrestricted_L95=bound(df.gain+df.weight, -1),
                fixed_L95=bound(excess, floor), null_common=uniform**n,
                null_optimized=np.prod(probs),
                # Exploratory sensitivity. Applies to clipped gains only.
                clipped_L95=bound(np.maximum(0, df.gain+.25*df.weight), -.25))

ems = ["mse", "error05", "auc", "auc0", "auc1", "gain05", "loss05"]
fair = []
for batch in ["new", "legacy", "all"]:
    for sc in ["static", "replay"]:
        for step in [0, 1, 2]:
            meta = dict(batch=batch, scenario=sc, horizon=step)

            def part(df):
                mask = df.scenario == sc
                if batch != "all":
                    mask &= df.batch == batch
                if step:
                    mask &= df.horizon == step
                return df[mask]

            def by_panel(df, cols):
                return df.groupby(key+["model"])[cols].mean().groupby(["project", "model"]).mean()

            raw = part(d)
            means = by_panel(raw, metrics)
            trial = by_panel(part(adapt), metrics)
            extra = by_panel(part(eq), ems)
            pairs = means.mse.unstack()
            for mdl, row in trial.groupby("model").mean().iterrows():
                candidate = trial.xs(mdl, level="model").mse
                explore.append(dict(**meta, model=mdl, **row,
                                    pct_mega=100*(1-candidate.mean()/pairs.mega.mean()),
                                    pct_relay=100*(1-candidate.mean()/pairs.relay.mean()),
                                    wins_relay=int((candidate < pairs.relay-1e-12).sum()),
                                    ties_relay=int(((candidate-pairs.relay).abs()<=1e-12).sum())))
            assert len(pairs) == dict(new=14, legacy=3, all=17)[batch]
            audit = part(a).groupby(key)[list(controls.values())].mean().groupby("project").mean()
            assert audit.index.equals(pairs.index)
            num = part(a).groupby("project").common.sum()
            for (pr, mdl), r in means.iterrows():
                project.append(dict(**meta, project=pr, model=mdl, n=num[pr], **r))
            for mdl, r in means.groupby("model").mean().iterrows():
                ref = pairs[mdl]
                fit = pairs.relay
                left = 100*(1-(fit.sum()-fit)/(ref.sum()-ref))
                overall.append(dict(**meta, model=mdl, projects=len(pairs), n=num.sum(),
                                    **r, gain=(ref-fit).mean(), fraction_pct=100*(1-fit.mean()/ref.mean()),
                                    wins=int((ref-fit > 1e-12).sum()), ties=int(((ref-fit).abs() <= 1e-12).sum()),
                                    loo_min=left.min(), loo_max=left.max()))
            for mdl, r in extra.groupby("model").mean().iterrows():
                ref = extra.xs(mdl, level="model").mse
                fit = pairs.common_relay
                fair.append(dict(**meta, model=mdl, **r,
                                 pct_common_relay=100*(1-fit.mean()/ref.mean()),
                                 wins_common_relay=int((ref-fit > 1e-12).sum())))
            for model, col in controls.items():
                for level, grouping in [("project", {}), ("region", merge), ("region_taxon", shared)]:
                    risk.append(inference(pairs[model]-pairs.relay, audit[col], grouping,
                                          dict(**meta, model=model, grouping=level)))
save(project, "project")
save(overall, "overall")
save(fair, "equal-summary")
save(explore, "retention-summary")
save(risk, "risk")
print("Checked 4,600 scores, 920 history controls, 552 retention tests and", len(f), "fold rows.")
