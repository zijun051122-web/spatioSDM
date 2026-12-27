"""Audit all paired cells and reproduce regional results from published CSVs."""
from pathlib import Path
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
def save(rows, suffix):
    pd.DataFrame(rows).to_csv(here/("front-"+suffix+".csv"), index=False,
                              float_format="%.12g", lineterminator="\n")

def close(a, b, tol=2.e-11):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)

d, audit, models, folds = [pd.read_csv(here/("front-"+n+".csv"))
                            for n in ["scores", "audit", "models", "folds"]]
key = ["project", "species"]
pair = key+["area", "horizon"]
assert len(d)==6080 and len(models)==76 and len(audit)==304
assert models.groupby("cohort").project.nunique().to_dict() == {"fresh":15,"relay":14,"atlas":3}
assert not models.duplicated(key).any() and not audit.duplicated(pair).any()
assert not d.duplicated(pair+["model"]).any()
assert d.groupby(pair).model.nunique().eq(20).all() and d.model.nunique()==20
assert (d.n == d.planned).all() and (d.n>0).all() and d.mse.between(0,1).all()
close(d.n,d.n0+d.n1)
close(d.positive,d.n1-d.losses+d.gains)
close(d.mse,(d.mse0.fillna(0)*d.n0+d.mse1.fillna(0)*d.n1)/d.n)
for i in ["n", "n0", "n1", "positive", "gains", "losses", "far_n", "eligible"]:
    assert d.groupby(pair)[i].nunique().eq(1).all()
assert (audit.max_penalty<=.04+1e-12).all()
assert (audit[audit.area=="east"].min_km>0).all()
close(audit[audit.area=="west"].min_km,0)
close(audit.gain,audit[["delta00","delta01","delta10","delta11"]].sum(axis=1))
basis = d.pivot(index=pair,columns="model",values="mse")
close(basis.mega-basis.protected,audit.set_index(pair).loc[basis.index].gain)
for rule in ["native","half","cost","top20","top75"]:
    alarm = d[rule+".alarm"]
    tp = d[rule+".tp"]
    close(alarm,tp+d[rule+".not_gain"])
    close(alarm,d[rule+".all_tp"]+d[rule+".fp"])
    close(tp/d.gains,d[rule+".gain_recall"])
    assert (tp<=d.gains+1e-10).all() and (alarm<=d.eligible+1e-10).all()
    if rule.startswith("top"):
        close(alarm,np.ceil(d.eligible*int(rule[3:])/100))
# Reconstruct each historical convex combination from archived fold moments.
sel = models.set_index(key)
tune = []
assert not folds.duplicated(key+["origin","step","east","kernel"]).any()
assert folds.groupby(key+["origin","step","east"]).kernel.nunique().eq(6).all()
for name, f in folds.groupby(key):
    m = sel.loc[name]
    assert (f.year>f.origin).all() and f.year.max()<=m.base
    assert f.origin.nunique()==m.origins and not m.fallback
    scores = {}
    for kernel,h in f.groupby("kernel"):
        assert h.groupby("origin").size().eq(2*h.groupby("origin").steps.first()).all()
        x,y,z = np.average(h[["window","cross","square"]],axis=0,weights=1/h.steps)
        w = np.clip(-y/z,0,1) if z>0 else 0.
        scores[kernel] = (x+2*w*y+w*w*z, w)
    loss, weight = scores[m.kernel]
    close(weight,m.weight,1e-8)
    close(loss,min(v[0] for v in scores.values()))
    tune.append(dict(project=name[0],species=name[1],kernel=m.kernel,
                     weight=weight,cv_mse=loss,cv_window=scores["window"][0]))
assert len(tune)==sum(~models.fallback)
assert models[models.fallback].kernel.eq("window").all()
save(tune,"selection")

# A zero gain in a fallback means that the window was used verbatim.
cv = models[key+["cohort","origins","fallback","kernel","weight"]].merge(
    pd.DataFrame(tune)[key+["cv_mse","cv_window"]],on=key,how="left",validate="1:1")
assert (cv.cv_mse.isna()==cv.fallback).all()
cv["cv_gain"] = (cv.cv_window-cv.cv_mse).fillna(0.)
scores = (basis.past_window-basis.auto).groupby(key+["area"]).mean().unstack()
scores["both"] = (scores.east+scores.west)/2
transfer = cv.merge(scores.reset_index(),on=key,validate="1:1")
assert len(transfer)==len(cv)
assert (transfer.loc[transfer.fallback,["east","west"]].abs()<1.e-12).all().all()
save(transfer,"transfer")

# Original project weights. For a merged cluster sum original contributions.
region = {"JPShoreYear":"Japan","Satochi":"Japan","Carpathia":"Romania",
          "Transylvania":"Romania","WetFlanders":"Belgium","ABVFlanders":"Belgium",
          "Ponderosa":"Arizona","Phoenix":"Arizona","Hertta":"Finland","FinnWBC":"Finland",
          "UKBBS":"Britain","NFPD":"Britain"}
joint = {**region,"WetFlanders":"Romania","ABVFlanders":"Romania","BBS_CO":"Arizona",
         "Hertta":"Fish","Hokkaido":"Fish","UKBBS":"Fish","NFPD":"Fish","FinnWBC":"Fish"}
# Published common-label minima for fixed predictions use the identical averaging order.
def risk(z, bad, cap, group):
    n=len(z)
    assert (bad>=-cap-1.e-10).all()
    x = pd.DataFrame(dict(z=z/n, bad=bad/n, weight=1/n))
    x = x.groupby([group.get(i,i) for i in x.index]).sum()
    j=len(x)
    def bound(floor):
        delta=x.z-floor
        assert min(delta)>=-1e-10
        if min(delta)<=0:
            return floor.sum()
        return floor.sum()+j*np.exp((np.log(.05)+np.log(delta).sum())/j)
    # Unrestricted risk, then the sharper bound guaranteed by the forecast rule.
    L = bound(-cap*x.weight)
    fixed = bound(x.bad)
    null = 1.
    if x.z.sum()>0:
        y = np.maximum(0,(x.z-x.bad).to_numpy())
        lo,hi=0.,y.max()
        for _ in range(100):
            mid=(lo+hi)/2
            if np.minimum(mid,y).sum()>-x.bad.sum():
                hi=mid
            else:
                lo=mid
        u=np.ones(j)
        u[y>0]=np.minimum(1.,lo/y[y>0])
        close(x.bad.sum()+np.dot(u,y),0.)
        null=np.prod(u)
    # Upper bound on the null tail probability for the pre-fixed product statistic.
    vals=x.z+cap*x.weight
    p=min(1.,np.exp(j*np.log(cap/j)-np.log(vals).sum())) if min(vals)>0 else 1.
    assert not (null>.05+1e-7 and L>1e-10)
    return dict(clusters=j,cap=cap,gain=x.z.sum(),L95=L,p_upper=p,
                fixed_L95=fixed,witness=null,universal_L95=bound(-x.weight))

project=[]
summary=[]
tests=[]
alerts=[]
columns = ["mse", "mse0","mse1","auc","error","far_mse","mean_score"]
rules = ["native","half","cost","top20","top75"]
for rule in rules:
    columns.extend([rule+"."+j for j in ["gain_recall","gain_precision","all_recall"]])
comp = {
    "protected":("mega","worst",.04),
    "dual":("mega","bad_dual",1.),
    "dual_vs_window":("window","bad_window",1.),
    "auto":("past_window","bad_auto",1.),
    "past_dual":("mega_history","bad_hist",1.),
    # A bounded comparator can *improve* by up to 1-(1-sqrt(.04))**2.
    # Add .04 for the protected forecast's possible loss increase.
    "protected_vs_prior":("bounded_habitat","bad_simple",.40)
}
groups={"project":{},"region":region,"linked":joint}
country = {**region, **{k:"US" for k in ["Rockies","Iowa","Estuary","Tennessee",
                                           "KelloggYear","JornadaYear"]}}
continent = {k:"NorthAmerica" if k=="Croche" or country.get(k)=="US"
             else "Asia" if country.get(k)=="Japan" else "Europe"
             for k in models[models.cohort=="fresh"].project.unique()}
for subset in ["fresh","relay","atlas","all"]:
    for block in ["east","west","both"]:
        for step in [0,1,2]:
            info = dict(cohort=subset,area=block,horizon=step)
            def part(frame):
                m=frame.year.notna()
                if subset!="all":
                    m &= frame.cohort==subset
                if block!="both":
                    m &= frame.area==block
                if step:
                    m &= frame.horizon==step
                return frame[m]

            def average(frame, variables, by):
                return (frame.groupby(by+["species","area"])[variables].mean()
                        .groupby(by+["species"]).mean().groupby(by).mean())

            raw=part(d)
            z=part(audit)
            total=average(raw,columns,["project","model"])
            level=total.mse.unstack()
            floors=average(z,[item[1] for item in comp.values()],["project"])
            assert level.index.equals(floors.index)
            sizes=z.groupby("project").n.sum()
            for (pr,model),row in total.iterrows():
                project.append(dict(**info,project=pr,model=model,n=sizes[pr],**row[columns[:7]]))
            for model,row in total.groupby("model").mean().iterrows():
                cand=level[model]
                ref=level.mega
                diff=ref-cand
                loo=100*(1-(cand.sum()-cand)/(ref.sum()-ref))
                summary.append(dict(**info,model=model,n=sizes.sum(),projects=len(level),
                                  **row[columns[:7]],gain=diff.mean(),
                                  rel_pct=100*(1-cand.mean()/ref.mean()),
                                  wins=int((diff>1e-12).sum()),ties=int((abs(diff)<=1e-12).sum()),
                                  loo_min=loo.min(),loo_max=loo.max()))
                sub=raw[raw.model==model]
                for rule in rules:
                    def sums(metric):
                        return sub[rule+"."+metric].sum()
                    alerts.append(dict(**info,model=model,rule=rule,units=len(sub),
                       usable=int((sub.gains>0).sum()),no_alert=int((sub[rule+".alarm"]==0).sum()),
                       n=sub.n.sum(),eligible=sub.eligible.sum(),gains=sub.gains.sum(),
                       alerts=sums("alarm"),hits=sums("tp"),non_gain=sums("not_gain"),
                       false_positive=sums("fp"),detected_hits=sums("all_tp"),
                       macro_recall=row[rule+".gain_recall"],macro_precision=row[rule+".gain_precision"],
                       macro_detection_recall=row[rule+".all_recall"],
                       pooled_recall=sums("tp")/sub.gains.sum() if sub.gains.sum() else np.nan,
                       pooled_precision=sums("tp")/sums("alarm") if sums("alarm") else np.nan))
            for comparison,(baseline,col,cap) in comp.items():
                model=comparison.split("_vs_")[0]
                gain=level[baseline]-level[model]
                sensitivity = {"country":country,"continent":continent} if subset=="fresh" else {}
                for name,group in {**groups,**sensitivity}.items():
                    # The combined cohort is descriptive, with prior archive reuse.
                    if subset=="all" and name!="project":
                        continue
                    tests.append(dict(**info,comparison=comparison,reference=baseline,
                       grouping=name,**risk(gain,floors[col],cap,group)))
save(project,"project")
save(summary,"overall")
save(alerts,"alerts")
save(tests,"risk")
print(f"Verified {len(d)} paired scores, {len(audit)} audits, {len(models)} series and {len(folds)} CV rows.")
print(pd.DataFrame(tests).query("cohort=='fresh' and area=='east' and horizon==0 and comparison=='protected'").to_string(index=False))

# Coordinate-to-station ambiguity. Keep this sensitivity outside the main table.
strict = pd.read_csv(here/"front-strict.csv")
assert len(strict)==320 and strict.project.nunique()==2
strict["project"]=strict.project.str.replace("Strict$","",regex=True)
strict["cohort"]="fresh"
orig=d.loc[d.cohort=="fresh",list(strict.columns)]
clean=orig[~orig.project.isin(["Satochi","Carpathia","JornadaYear"])]
merged=pd.concat([clean,strict],ignore_index=True)
testrows=[]
for case, data in [("unchanged",orig),("omit_three",clean),("strict_ids",merged)]:
    for zone in ["east","west","both"]:
        z=data[data.area==zone] if zone!="both" else data
        assert not z.duplicated(pair+["model"]).any()
        assert z.groupby(pair).model.nunique().eq(20).all()
        m=z.groupby(["project","model"]).mse.mean().unstack()
        n=z[z.model=="mega"].n.sum()
        for method in ("protected","dual","auto","past_window","habitat","bounded_habitat","mega_native"):
            improvement=m.mega-m[method]
            cap=.04 if method in ["protected","bounded_habitat"] else 1.
            gain=improvement/len(m)
            group=[region.get(i,i) for i in gain.index]
            values=(gain+cap/len(m)).groupby(group).sum()
            count=len(values)
            lower=count*np.exp((np.log(.05)+np.log(values).sum())/count)-cap
            testrows.append(dict(sensitivity=case,area=zone,model=method,projects=len(m),
                  clusters=count,n=n,mega=m.mega.mean(),mse=m[method].mean(),
                  gain=improvement.mean(),pct=100*improvement.mean()/m.mega.mean(),
                  wins=(improvement>1e-12).sum(),L95=lower))
save(testrows,"sensitivity")

origin = pd.read_csv(here/"front-origin.csv")
assert len(origin)==1200 and not origin.duplicated(pair+["model"]).any()
close(origin.mse,origin.bias2+origin.centered)
match = origin.merge(d,on=pair+["model"])
assert len(match)==960
close(match.mse_x,match.mse_y)
assert origin[origin.model=="native_limited"].penalty.max()<=.04+1e-10
# Native baseline check with the same postprocessing budget. Exploratory only.
diagnostic = []
for zone in ["east","west","both"]:
    h = origin[origin.area==zone] if zone!="both" else origin
    metrics = ["mse","bias2","centered","gain_recall","native_gain_recall","abs_window","abs_prior"]
    z = h.groupby(key+["model"])[metrics].mean().groupby(["project","model"]).mean()
    by = z.mse.unstack()
    for label,val in z.groupby("model").mean().iterrows():
        j=h[h.model==label]
        base=by.mega_native
        cap=.04 if label=="native_limited" else 1.
        w=(base-by[label]+cap)/len(by)
        u=w.groupby([region.get(i,i) for i in w.index]).sum()
        lower=len(u)*np.exp((np.log(.05)+np.log(u).sum())/len(u))-cap
        diagnostic.append(dict(area=zone,model=label,**val,budget=j.budget.sum(),hits=j.hits.sum(),
            native_budget=j.native_budget.sum(),native_hits=j.native_hits.sum(),
            pct_vs_native=100*(1-val.mse/base.mean()),L95_vs_native=lower))
save(diagnostic,"origin-summary")

# Direct transition scores are additional exploratory policies.
event = pd.read_csv(here/"front-turnover.csv")
assert len(event)==1216 and not event.duplicated(pair+["model","rule"]).any()
extra = []
for rule in ["top20","top75"]:
    cols = ["eligible","gains",rule+".alarm"]
    joined = event[event.rule==rule].merge(d[pair+["model"]+cols],on=pair+["model"],
                                             validate="1:1",suffixes=("","_ref"))
    assert len(joined)==608
    for col in ["eligible","gains"]:
        close(joined[col],joined[col+"_ref"])
    close(joined.alerts,joined[rule+".alarm"])
    close(joined.hits/joined.gains,joined.recall)
    assert ((joined.hits<=joined.alerts+1e-9)&(joined.hits<=joined.gains+1e-9)).all()
    for subset in ["fresh","relay","atlas","all"]:
        frame = joined if subset=="all" else joined[joined.cohort==subset]
        for (model,area),h in frame.groupby(["model","area"]):
            vals = h.groupby(key).recall.mean().groupby("project").mean()
            extra.append(dict(cohort=subset,area=area,rule=rule,model=model,
                 units=len(h),exact=(h.requested==h.used).sum(),no_pairs=(h.pairs==0).sum(),
                 gains=h.gains.sum(),alerts=h.alerts.sum(),hits=h.hits.sum(),
                 macro_recall=vals.mean(),pooled_precision=h.hits.sum()/h.alerts.sum()))
save(extra,"turnover-summary")
