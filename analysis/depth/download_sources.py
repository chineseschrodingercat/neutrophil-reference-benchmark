import hashlib
import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "source_raw"
RAW.mkdir(exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def download(url):
    p = RAW / url.rsplit("/", 1)[-1]
    t = time.time()
    try:
        if not p.exists():
            with requests.get(url, stream=True, timeout=(30, 120)) as r:
                r.raise_for_status()
                expected = int(r.headers.get("Content-Length", 0))
                with p.with_suffix(p.suffix + ".part").open("wb") as f:
                    for b in r.iter_content(1 << 20):
                        f.write(b)
                actual = p.with_suffix(p.suffix + ".part").stat().st_size
                if expected and actual != expected:
                    raise ValueError((expected, actual))
                p.with_suffix(p.suffix + ".part").replace(p)
        row = {
            "url": url,
            "file": str(p),
            "bytes": p.stat().st_size,
            "sha256": sha(p),
            "status": "downloaded",
            "seconds": round(time.time() - t, 2),
        }
    except Exception as e:
        row = {"url": url, "status": "failed", "error": repr(e)}
    print(json.dumps(row), flush=True)
    return row


if __name__ == "__main__":
    entries = json.loads((ROOT / "download_manifest.json").read_text())
    assert len(entries) == 7
    for item in entries:
        f = RAW / item["file"]
        if not f.exists():
            download(item["public_url"])
        assert sha(f) == item["sha256"], f
