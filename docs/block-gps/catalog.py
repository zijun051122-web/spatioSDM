"""Snapshot the public Movebank Data Repository GPS search and data file IDs."""
import requests, time, json, pathlib, collections, concurrent.futures as cf
base="https://datarepository.movebank.org/server/api/"
root=pathlib.Path(__file__).resolve().parent
cache=root/"cache"
cache.mkdir(exist_ok=True)
def get(q,tag):
    f=cache/(tag+".json")
    if f.exists():return json.loads(f.read_text(encoding="utf8"))
    for i in range(3):
        try:
            r=requests.get(base+q,timeout=55)
            r.raise_for_status()
            a=r.json()
            f.write_bytes(r.content)
            return a
        except Exception as e:
            print(tag,str(e)[:100],flush=True)
            time.sleep(2+i)
    return {}
def files(a):
    tag=a["uuid"]
    z=get(f"core/items/{tag}/bundles?embed=bitstreams",tag)
    v=[]
    for i in z.get('_embedded',{}).get('bundles',[]):
        if i['name']!='ORIGINAL':continue
        try:b=i['_embedded']['bitstreams']['_embedded']['bitstreams']
        except KeyError:continue
        for t in b:
            if t['name'].lower().endswith('.csv') and "reference" not in t["name"].lower():
                v.append([t["uuid"],t["name"],t["sizeBytes"]])
    return dict(a,files=v)
def discover():
    data={}
    for page in range(20):
        x=get(f'discover/search/objects?size=100&query=GPS&page={page}',f'search{page}')['_embedded']['searchResult']
        for r in x['_embedded']['objects']:
            i=r['_embedded']['indexableObject']
            def getmeta(k):
                return '|'.join(t['value'] for t in i['metadata'].get(k,[]))
            if getmeta('dspace.entity.type')!='Datapackage': continue
            d=dict(uuid=i["id"],name=i["name"],doi=getmeta("dc.identifier.doi"),study=getmeta("mdr.study.id"),
                   license=getmeta("dc.rights.uri"),author=getmeta("dc.contributor.author"),
                   species=getmeta("dwc.ScientificName"),sensor=getmeta("sensor.name"),
                   n=getmeta("mdr.animal.count"),m=getmeta("mdr.location.count"))
            data[i["id"]]=d
        if page+1>=x["page"]["totalPages"]:break
    return list(data.values())
if __name__=="__main__":
    x=discover()
    print(len(x),collections.Counter(i['license'] for i in x),flush=True)
    print(x[:2],flush=True)
    (cache/"all.json").write_text(json.dumps(x,indent=1),encoding="utf8")
