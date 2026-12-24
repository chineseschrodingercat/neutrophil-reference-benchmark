"""Copy only the verified analysis distribution to a fresh working directory."""

import argparse
from pathlib import Path
import shutil

from verify_release import ROOT, verify


def prepare(destination):
    files = verify()
    destination.mkdir(parents=True, exist_ok=False)
    for name in files + ["MANIFEST.json"]:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, target)
    verify(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, required=True)
    prepare(parser.parse_args().destination.resolve())
