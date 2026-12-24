"""Verify the distributed specifications and, optionally, downloaded files."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_inputs():
    with (ROOT.parent / "environment/input_hashes.tsv").open(encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check_inputs(full=False):
    specs = json.loads((ROOT / "specifications.json").read_text("utf8"))
    for name, info in specs.items():
        if digest(ROOT / name) != info["sha256"]:
            raise ValueError(f"Specification differs from this distribution: {name}")
    files = read_inputs()
    if len({f["relative_path"] for f in files}) != len(files):
        raise ValueError("Duplicate source entry")
    by_name = {f["relative_path"]: f["sha256"] for f in files}
    for record in json.loads((ROOT / "depth/frozen_input_hashes.json").read_text("utf8")):
        file = record["file"]
        actual = by_name[file] if file in by_name else digest(ROOT / file)
        if record["sha256"] != actual:
            raise ValueError(f"Marker or model checksum mismatch: {file}")
    seven = json.loads((ROOT / "depth/sample_manifest.json").read_text("utf8"))
    expected = {f"GSM{i}" for i in range(5676978, 5676985)}
    if len(seven) != 7 or {s["GSM"] for s in seven} != expected:
        raise ValueError("Unexpected depth challenge samples")
    for item in json.loads((ROOT / "depth/download_manifest.json").read_text("utf8")):
        if by_name["depth/source_raw/" + item["file"]] != item["sha256"]:
            raise ValueError(item["file"])
    with (ROOT / "studies/audit/atherosclerosis_sample_inventory.tsv").open(
        encoding="utf8"
    ) as stream:
        samples = [
            r["gsm"] for r in csv.DictReader(stream, delimiter="\t") if int(r["ADT_features"]) > 0
        ]
    if len(set(samples)) != 6 or any(
        sum("/atherosclerosis/" + sid in x for x in by_name) != 3 for sid in samples
    ):
        raise ValueError("Expected six plaque records with three files each")
    print(f"Checked {len(specs)} specifications and {len(files)} source entries.")
    if full:
        for f in files:
            p = ROOT / f["relative_path"]
            if not p.is_file() or p.stat().st_size != int(f["bytes"]) or digest(p) != f["sha256"]:
                raise ValueError(f"Missing or mismatched source: {p}")
        print("All external files match.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--all",
        action="store_true",
        help="Check the source files after downloading and extracting them",
    )
    check_inputs(cli.parse_args().all)
