import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

sys.stdout.reconfigure(encoding="utf-8")
P = Path(__file__).resolve().parent


def fetch(job):
    dest = P / job["path"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    log = {"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **job}
    if dest.exists():
        log.update(status="already_exists", bytes=dest.stat().st_size)
        return log
    partial = dest.with_name(dest.name + ".partial")
    start = time.monotonic()
    n = 0
    md5 = hashlib.md5()
    sha = hashlib.sha256()
    try:
        with requests.get(job["url"], timeout=(15, 90), stream=True) as r:
            r.raise_for_status()
            log.update(
                http_status=r.status_code,
                content_type=r.headers.get("Content-Type"),
                final_url=r.url,
            )
            last = time.monotonic()
            with partial.open("wb") as out:
                for block in r.iter_content(4 * 1024 * 1024):
                    if not block:
                        continue
                    out.write(block)
                    md5.update(block)
                    sha.update(block)
                    n += len(block)
                    if time.monotonic() - last > 25:
                        print(
                            json.dumps(
                                {"progress": job["path"], "MB": round(n / 1e6, 1)},
                                ensure_ascii=False,
                            ),
                            flush=True,
                        )
                        last = time.monotonic()
        log.update(bytes=n, md5=md5.hexdigest(), sha256=sha.hexdigest())
        if "expected_md5" in job and md5.hexdigest() != job["expected_md5"]:
            raise ValueError("MD5 mismatch")
        if "expected_bytes" in job and n != job["expected_bytes"]:
            raise ValueError("Size mismatch")
        if "magic_hex" in job and not partial.open("rb").read(16).startswith(
            bytes.fromhex(job["magic_hex"])
        ):
            raise ValueError("File signature mismatch")
        partial.rename(dest)
        log["status"] = "downloaded_verified"
    except Exception as e:
        log.update(status="failed", error=str(e), partial_bytes=n)
    log["seconds"] = round(time.monotonic() - start, 1)
    return log


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("jobs")
    a.add_argument("--workers", type=int, default=3)
    args = a.parse_args()
    spec = P / args.jobs
    jobs = json.loads(spec.read_text(encoding="utf-8"))
    results = []
    manifest = spec.with_name(spec.stem + "_results.json")
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for f in as_completed([ex.submit(fetch, j) for j in jobs]):
            res = f.result()
            results.append(res)
            print(json.dumps(res, ensure_ascii=False), flush=True)
            manifest.write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
