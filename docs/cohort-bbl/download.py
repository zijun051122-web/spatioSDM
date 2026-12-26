"""Fetch the 2025 NABBP data release directly from the USGS public ZIP."""
import requests, pathlib, json, hashlib, os, time, zipfile
root=pathlib.Path(__file__).resolve().parent
folder=root/"cache"
folder.mkdir(exist_ok=True)
def metadata():
    path=folder/'archive.json'
    if not path.exists():
        r=requests.get('https://www.sciencebase.gov/catalog/item/68837a85d4be027deba86316?format=json',timeout=80)
        r.raise_for_status()
        path.write_bytes(r.content)
    return json.loads(path.read_text(encoding='utf8'))['files']
def fetch(f):
    size=f['size']
    path=folder/f['name']
    if not path.is_file() or path.stat().st_size!=size:
        part=path.with_suffix('.part')
        for j in range(3):
            try:
                with requests.get(f['downloadUri'],stream=True,timeout=95) as r:
                    r.raise_for_status()
                    with part.open('wb') as dest:
                        for k,t in enumerate(r.iter_content(131072)):
                            dest.write(t)
                            if k%120==0:print(path.name,round(dest.tell()/1e6,1),'MB',flush=True)
                    if part.stat().st_size==size:
                        part.replace(path)
                        break
            except requests.RequestException as e:
                print(str(e)[:120],flush=True)
                time.sleep(3)
    if path.is_file():
        with path.open('rb') as fd:
            assert hashlib.file_digest(fd,'md5').hexdigest()==f['checksum']['value']
        if path.suffix=='.zip':print(path.name,zipfile.ZipFile(path).namelist()[:15])
    else: print('Download failed',path)
def get_bluebirds(f):
    # Parse only the group 33 member, checking descriptor and SHA-256.
    import zlib,struct
    name="NABBP_2025_grp_33.csv"
    start,end=95746814,137371247
    digest="0d1b3f055fc6cee321612557b951064bfe166da3e5ac40715f7f362bd0082585"
    out=folder/name
    if out.exists() and hashlib.sha256(out.read_bytes()).hexdigest()==digest:return out
    if f["checksum"]["value"]!="58b00130cdccc70795e7f61aed0a7d52":
        raise RuntimeError("USGS archive release changed")
    raw=None
    for t in range(3):
        try:
            with requests.get(f["downloadUri"],stream=True,timeout=100) as r:
                r.raise_for_status()
                buf=bytearray()
                for chunk in r.iter_content(131072):
                    buf.extend(chunk)
                    if len(buf)>=end:
                        raw=buf[start:end]
                        break
            if raw:break
        except requests.RequestException:
            time.sleep(2)
    if not raw:raise IOError("Incomplete USGS member")
    n,m=struct.unpack("<HH",raw[26:30])
    assert raw[:4]==b"PK\x03\x04" and raw[30:30+n].decode()==name
    mark,crc,packed,length=struct.unpack("<4I",raw[-16:])
    assert mark==0x08074B50 and packed==len(raw)-46-n-m
    content=zlib.decompress(raw[30+n+m:-16],-15)
    assert len(content)==length and zlib.crc32(content)==crc
    assert hashlib.sha256(content).hexdigest()==digest
    out.write_bytes(content)
    return out
if __name__=='__main__':
    files=metadata()
    fetch(files[1])
    get_bluebirds(files[6])
