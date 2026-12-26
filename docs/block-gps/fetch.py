from catalog import *
import hashlib,re,sys
def valid(i):
    return ('Homo sapiens' not in i['species'] and 'GPS' in i['sensor'] and i['n'].isdigit() and int(i['n'])>=10 and
             i['m'].isdigit() and int(i['m'])<=180000 and i['study'].isdigit() and
             i['doi'] and i['author'] and "|" not in i['license'] and
             ("/by/" in i['license'] or "/zero/" in i['license']))
def process(a):
    tag=a['study']
    res=files(a)
    for entry in res["files"]:
        uid,n,size=entry
        if size>16e6 or size<5000 or re.search(r'(?i)acceleration|accelerometer|magnetometer|metadata|_acc\.csv|habitat',n):continue
        f=cache/(uid+'.csv')
        if not f.exists():
            for t in range(2):
                try:
                    r=requests.get(base+'core/bitstreams/'+uid+'/content',timeout=55)
                    r.raise_for_status()
                    if len(r.content)==size:f.write_bytes(r.content)
                    break
                except Exception as e:
                    print(tag,str(e)[:60],flush=True);time.sleep(3)
        if f.exists():entry.append(hashlib.sha256(f.read_bytes()).hexdigest())
    (cache/("entry"+tag+".json")).write_text(json.dumps(res),encoding="utf8")
    print(tag,len(res["files"]),flush=True)
if __name__=="__main__":
    for idx in range(5):
        path=cache/("search%d.json"%idx)
        if not path.exists(): continue
        a={}
        for r in json.loads(path.read_text(encoding="utf8"))['_embedded']['searchResult']['_embedded']['objects']:
            i=r['_embedded']['indexableObject']
            def field(k):return '|'.join(t['value'] for t in i['metadata'].get(k,[]))
            d=dict(uuid=i["id"],name=i["name"],doi=field("dc.identifier.doi"),study=field("mdr.study.id"),
                   license=field("dc.rights.uri"),author=field("dc.contributor.author"),
                   species=field("dwc.ScientificName"),sensor=field("sensor.name"),
                   n=field("mdr.animal.count"),m=field("mdr.location.count"))
            if valid(d):a[d["study"]]=d
        print('page',idx,len(a),flush=True)
        with cf.ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(process,a.values()))
