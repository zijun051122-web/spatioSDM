"""Independent split, aggregation, and finite-cluster checks. Python >=3.9."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
from math import prod, isclose
from statistics import fmean

base = Path(__file__).parent
def read(suffix):
    with (base / ('transferable-'+suffix+'.csv')).open(encoding="utf-8") as f:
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
    for mode in ('later','joint','both','reverse','fixed'):
        k=min(5,max(int(z['rank']) for z in raw)) if mode=='joint' else 2
        for f in range(1,k+1) if mode=='joint' else [1 if mode=='reverse' else 2]:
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
cols=list(folds[0])[list(folds[0]).index('observed_min'):]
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
    rows=reduce(d,'batch mode dataset series year',which+'-years',True)
    rows=reduce(rows,'batch mode dataset series',which+'-series')
    studies=reduce(rows,'batch mode dataset',which+'-studies')
    grouped=index(studies,'batch mode')
    for m in read(which+'-summary'):
        v=grouped[m['batch'],m['mode']]
        avg=lambda k: fmean(float(t[k]) for t in v)
        check(m['risk'],avg(m['model']))
        check(m['stable_vs'],1-avg('stable')/avg(m['model']))
        check(m['stable_wins'],sum(float(t[m['model']])-float(t['stable'])>1e-10 for t in v))
    print(which,len(d),'fold-periods checked')
weights=index(read('weights'),'mode variant alt')
B=.08000001
for r in read('inference'):
    z=weights[r['mode'],r['variant'],r['alt']]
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
    for f,prob,val in [('keep',r['prob'],r['null']),('limit_keep',.0501,r['ceiling'])]:
        a=[float(t[f]) for t in z]
        check(prod(a),prob)
        if val=='NA':
            assert f=='keep' and float(prob)==0 and sum(u*float(t['bad']) for u,t in zip(w,z))>=0
            continue
        check(val,sum(u*(c*b+(1-c)*float(t['bad'])) for u,c,b,t in zip(w,a,y,z)))
    assert float(r['prob'])==0 or float(r['null'])<=1e-10
for r in read("joint-null"):
    v=[t for t in read("joint-alternatives") if t["kind"]==r["kind"]]
    assert len(v)==3
    check(float(r["Wisconsin"])*float(r["Kalahari"]),r["probability"])
    assert float(r["probability"])>.05
    for mode in ("joint","later"):
        total=0
        for t in v:
            keep=float(r[t["cluster"]])
            val=.76*float(t["first_"+mode])+.24*float(t["second_"+mode])
            check(val,t["alt_"+mode])
            total+=keep*float(t[mode])+(1-keep)*val
        check(total/3,r[mode])
        assert total<0
for r in read("extended-summary"):
    v=[t for t in read("new-studies")+read("extra-studies")
       if t['batch'] in ('direct','additional') and t['mode']==r['mode']]
    check(len(v),r['studies'])
    check(sum(int(t['n']) for t in v),r['test'])
    check(fmean(float(t[r['model']]) for t in v),r['risk'])
print("Verified every primary split, summary, cluster test, extended panel and joint adverse law.")
