"""Independent split, aggregation, and finite-cluster checks. Python >=3.9."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
from math import prod, isclose
from statistics import fmean

base = Path(__file__).parent
def read(suffix):
    with (base / ('pivot-'+suffix+'.csv')).open(encoding="utf-8") as f:
        return list(DictReader(f))

def index(data, keys):
    result = defaultdict(list)
    for row in data:
        result[tuple(row[k] for k in keys.split())].append(row)
    return result

def check(x,y):
    assert isclose(float(x),float(y),rel_tol=1e-9,abs_tol=2e-11), (x,y)

s = index(read("new-split"),"dataset series")
folds = read("new-folds")
obs = {}
for r in folds:
    key = (r['dataset'],r['series'],r['mode'],int(r['fold']),int(r['year']))
    assert key not in obs
    obs[key] = r
seen=set()
for name,raw in s.items():
    years=sorted(set(int(z['year']) for z in raw))
    end=years[2*len(years)//3-1]
    for mode in ('later','joint','fixed'):
        k=int(raw[0]['parts']) if mode=='joint' else 2
        for f in range(1,k+1) if mode=='joint' else [2]:
            tr,te=[],defaultdict(list)
            for z in raw:
                yr=int(z['year'])
                held=int(z['rank'])%k==f%k
                if (mode=='fixed' or yr<=end) and (not held or mode=='later'):
                    tr.append(z)
                if (mode=='fixed' or yr>end) and (held or mode=='later'):
                    te[yr if mode!='fixed' else 0].append(z)
            for yr,v in te.items():
                key=(*name,mode,f,yr)
                q=obs[key]
                seen.add(key)
                g=set(z['rank'] for z in tr)
                check(q['train'],sum(int(z['n']) for z in tr))
                check(q['test'],sum(int(z['n']) for z in v))
                check(q['shared'],sum(int(z['n']) for z in v if z['rank'] in g))
                assert mode=='fixed' or int(q['last'])<yr
                assert mode=='later' or int(q['shared'])==0
assert set(obs)==seen
cols='exponential pivot gamma local stable lognormal no_gate no_center post_cap stable_exp no_gate_center observed_min minimum gate near mid far active'.split()
def reduce(data,keys,file,first=False):
    archived=index(read(file),keys)
    inp=index(data,keys)
    assert inp.keys()==archived.keys()
    for k,rows in inp.items():
        q,=archived[k]
        n=[int(x['test' if first else 'n']) for x in rows]
        check(q['n'],sum(n))
        w=n if first else [1]*len(n)
        for col in cols:
            check(q[col],sum(float(r[col])*a for r,a in zip(rows,w))/sum(w))
    return [v[0] for v in archived.values()]

for which in ['new','history']:
    d=read(which+'-folds')
    for q in d:
        check(sum(float(q[c]) for c in ("near","mid","far")),float(q['exponential'])-float(q['pivot']))
        assert float(q['observed_min'])+1e-9>=float(q['minimum'])>=-.08000001
        if int(q["active"])==0:check(q["exponential"],q["pivot"])
    rows=reduce(d,'batch mode dataset series year',which+'-years',True)
    rows=reduce(rows,'batch mode dataset series',which+'-series')
    studies=reduce(rows,'batch mode dataset',which+'-studies')
    grouped=index(studies,'batch mode')
    for m in read(which+'-summary'):
        v=grouped[m['batch'],m['mode']]
        avg=lambda k: fmean(float(t[k]) for t in v)
        check(m['risk'],avg(m['model']))
        check(m['pivot_vs'],1-avg('pivot')/avg(m['model']))
        check(m['wins'],sum(float(t[m['model']])-float(t['pivot'])>1e-10 for t in v))
        check(m['ties'],sum(abs(float(t[m['model']])-float(t['pivot']))<=1e-10 for t in v))
        check(m['vs_exp'],1-avg(m['model'])/avg('exponential'))
        check(m['studies'],len(v))
        check(m['n'],sum(int(t['n']) for t in v))
        check(float(m['wins'])+float(m['ties'])+float(m['losses']),len(v))
    print(which,len(d),'fold-periods checked')
weights=index(read('weights'),'mode scheme')
B=.08000001
for r in read('inference'):
    z=weights[r['mode'],r['scheme']]
    J=len(z)
    w=[float(a['weight']) for a in z]
    y=[float(a['y']) for a in z]
    check(sum(w),1)
    check(r['gain'],sum(a*b for a,b in zip(w,y)))
    def e(t):
        ev=[]
        for alpha in (.2,.4,.6,.8,.95,.95/(J*max(w))):
            h=[alpha*J*q for q in w]
            a,b=0.,1.
            for _ in range(70):
                mid=(a+b)/2
                if sum(max(x,mid) for x in h)>J:b=mid
                else:a=mid
            ev.append(prod((max(x,b)+x*v/B)/(1+alpha*t/B) for x,v in zip(h,y)))
        return fmean(ev)
    check(r['E'],e(0))
    check(r['p'],min(1,1/e(0)))
    if float(r['lower'])>-B:check(e(float(r['lower'])),40)
    else:assert e(-B)<=40
    for t in z:check(t['weight'],int(t['m'])/int(r['N']))
    if r['scheme'] in ('primary','USGS'):
        v=[t for t in read("new-studies") if t["batch"]=="primary" and t["mode"]==r["mode"]]
        check(r["gain"],fmean(float(t['exponential'])-float(t['pivot']) for t in v))
for r in read('null'):
    q=[t for t in read("new-studies") if t["batch"]=="primary" and t["mode"]==r["mode"]]
    check(r["panel"],fmean(float(t['exponential'])-float(t['pivot']) for t in q))
    x,=[t for t in q if t["dataset"]=="westerholz_blue_tit"]
    check(r['actual'],float(x["exponential"])-float(x["pivot"]))
    stats=index(read('null-folds'),'mode fold year')
    den=defaultdict(int)
    total=defaultdict(float)
    for t in folds:
        if t["mode"]==r["mode"] and t["dataset"]==x["dataset"]:
            y=t["year"]
            m,=stats[t["mode"],t["fold"],y]
            total[y]+=int(t["test"])*float(m["gain"])
            den[y]+=int(t["test"])
    check(r['alternative'],fmean(total[y]/den[y] for y in total))
    check(r['panel_alt'],float(r['panel'])+(float(r['alternative'])-float(r['actual']))/4)
    p=float(r['keep'])
    check(r['expectation'],p*float(r['panel'])+(1-p)*float(r['panel_alt']))
    assert p>.05 and float(r["expectation"])<0
for key,g in index(read('sensitivity'),'mode permutation').items():
    assert len(g)==4
    if int(key[1])>=0:check(sum(int(x['n']) for x in g),679)
    if int(key[1])==0:
        for t in g:
            q,=[a for a in read('new-studies') if a['mode']==key[0] and a['dataset']==t['dataset']]
            for m in ('gamma','pivot','exponential','local','stable'):check(q[m],t[m])
previous=index(read("history-studies"),"batch mode dataset")
for t in read("gap-studies"):
    q,=previous["previous",t["mode"],t["dataset"]]
    for m in ("local","stable","gamma"):check(q[m],t[m])
    check(q["exponential"],t["exp"])
    check(float(t["ref"])+float(t["update"]),t["net"])
assert all(int(t["test_missing"])==0 for t in read('new-omit'))
projects=index(read('new-studies'),'mode dataset')
for t in read("bands"):
    d,=projects[t['mode'],t['dataset']]
    check(t["loss"],d[t["model"]])
    check(t['gain'],sum(float(t[k]) for k in ('near','mid','far')))
    check(t["gain"],float(d["exponential"])-float(t["loss"]))
for t in read("comparators"):
    d,=projects[t["mode"],t["dataset"]]
    check(t["gated"],float(d["exponential"])-float(d["pivot"]))
    check(float(t["L"])-float(t["Q"]),float(d["exponential"])-float(d["no_gate"]))
from hashlib import sha256
src=(base.parent/"R"/"pivot_kernel.R").read_bytes().replace(b"\r\n",b"\n")
frozen=src.replace(b",fit_shape=FALSE)",b")")
assert sha256(frozen).hexdigest().upper() in (base/"pivot-design.md").read_text("utf8")
config=max((x for x in read("development") if float(x["B"])==.08),key=lambda x:float(x["balance"]))
assert int(config["config"])==64
print("Verified splits, weights, losses, component gains, finite-cluster tests and joint counterexample.")
