"""Read public Figshare file in checked byte ranges. Resumable, validates repository MD5."""

import concurrent.futures
import datetime
import hashlib
import json
import threading
import time
from pathlib import Path

import requests

D = Path(__file__).resolve().parent / "sources"
D.mkdir(exist_ok=True)
import sys

id = int(sys.argv[1])
(f,) = [
    x
    for x in json.loads((D / "Sinha_figshare.json").read_text(encoding="utf8"))["files"]
    if x["id"] == id
]
f["checksum"] = "md5:" + f["computed_md5"]
f["key"] = str(id) + "_" + f["name"]
u = f["download_url"]
n = f["size"]
chunk = 48 * 1024 * 1024
dest = D / f["key"]
tmp = D / (f["key"] + ".part")
lock = threading.Lock()
ledger = D / (str(id) + "_ranges.json")
log = json.loads(ledger.read_text()) if ledger.exists() else {}


def H(p, t):
    with p.open("rb") as st:
        return hashlib.file_digest(st, t).hexdigest()


def get(a):
    b = min(a + chunk, n) - 1
    if str(a) in log:
        with tmp.open("rb") as fp:
            fp.seek(a)
            d = fp.read(b - a + 1)
        if hashlib.sha256(d).hexdigest() == log[str(a)]:
            return
    for attempt in range(7):
        try:
            with requests.get(
                u,
                headers={"Range": f"bytes={a}-{b}", "Accept-Encoding": "identity"},
                timeout=(25, 65),
                stream=True,
            ) as r:
                if r.status_code == 429:
                    time.sleep(int(r.headers.get("Retry-After", 60)))
                    continue
                r.raise_for_status()
                assert (
                    r.status_code == 206 and r.headers.get("Content-Range") == f"bytes {a}-{b}/{n}"
                ), (r.status_code, r.headers.get("Content-Range"))
                buf = b"".join(r.iter_content(1024 * 1024))
                assert len(buf) == b - a + 1
            with tmp.open("r+b") as fp:
                fp.seek(a)
                fp.write(buf)
            with lock:
                log[str(a)] = hashlib.sha256(buf).hexdigest()
                stage = ledger.with_suffix(".staging")
                stage.write_text(json.dumps(log, sort_keys=True, indent=1))
                stage.replace(ledger)
                print(
                    datetime.datetime.now().isoformat(),
                    len(log),
                    a,
                    b,
                    round((b - a + 1) / (time.monotonic() - t0) * len(log) / 1e6, 2),
                    "MB/s",
                    flush=True,
                )
            return
        except Exception as e:
            print("retry", a, attempt, str(e)[:200], flush=True)
            time.sleep(4 * (attempt + 1))
    raise RuntimeError(a)


t0 = time.monotonic()
if not dest.exists():
    if not tmp.exists():
        with tmp.open("xb") as fp:
            fp.truncate(n)
    assert tmp.stat().st_size == n
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(get, range(0, n, chunk)))
    assert "md5:" + H(tmp, "md5") == f["checksum"]
    tmp.rename(dest)
else:
    assert "md5:" + H(dest, "md5") == f["checksum"]
(D / (str(id) + "_confirm.json")).write_text(
    json.dumps(dict(file=f, sha256=H(dest, "sha256")), indent=2)
)
print("VERIFIED", n, flush=True)
