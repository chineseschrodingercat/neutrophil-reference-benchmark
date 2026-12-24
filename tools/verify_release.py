"""Check the files needed for an offline run, without importing scientific packages."""

from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def verify(root=ROOT):
    files = json.loads((root / "MANIFEST.json").read_text(encoding="utf-8"))["sha256"]
    for name, checksum in files.items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise FileNotFoundError(name)
        if sha256(path.read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Checksum mismatch for {name}")
    return list(files)


if __name__ == "__main__":
    print(f"Verified {len(verify())} files.")
