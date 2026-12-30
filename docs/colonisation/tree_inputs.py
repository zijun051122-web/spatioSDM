"""Fetch three files from EnviDat.531, or read a local full ZIP as argv[2]."""
import io
from pathlib import Path
import struct
import sys
import zipfile
import zlib
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

URL = ("https://www.envidat.ch/dataset/4e735cce-be7e-4279-9f96-893d8d789924/"
       "resource/0f59997f-3e90-4b25-9e5b-37b641d9769b/download/exampleapplicationstreemig.zip")
SIZE = 1686005000
PREFIX = "ExampleApplicationsTreeMig/TMEnvironmentExampleAppl/"
FILES = ("C/ZH_LU.txt", "P/TreePars.txt", "E/ZH_withLU.txt")
http = requests.Session()
http.mount("https://", HTTPAdapter(max_retries=Retry(
    total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))))


def get(start, stop):
    with http.get(URL, headers={"Range": f"bytes={start}-{stop-1}"},
                  stream=True, timeout=180) as r:
        if r.status_code != 206 or r.headers.get("Content-Range") != (
                f"bytes {start}-{stop-1}/{SIZE}"):
            raise ValueError("Range unavailable. Pass the complete local ZIP as argument 2.")
        return r.content


def item_bytes(z, path, offset):
    if not offset:
        return z.read(path)
    info = z.getinfo(path)
    start = offset + info.header_offset
    data = get(start, min(SIZE, start + 4096 + info.compress_size))
    if not data.startswith(b"PK\x03\x04"):
        raise ValueError("Bad file signature")
    i = 30 + sum(struct.unpack("<HH", data[26:30]))
    body = data[i:i+info.compress_size]
    if info.compress_type == 8:
        body = zlib.decompress(body, -15)
    if len(body) != info.file_size or zlib.crc32(body) != info.CRC:
        raise ValueError("Corrupt entry")
    return body


raw = Path(sys.argv[1]) / "raw"
offset = 0 if len(sys.argv) > 2 else SIZE - 131072
archive = io.BytesIO(get(offset, SIZE)) if offset else sys.argv[2]
with zipfile.ZipFile(archive) as z:
    for name in FILES:
        target = raw / (PREFIX + name)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(item_bytes(z, PREFIX + name, offset))
        print(name, target.stat().st_size)
