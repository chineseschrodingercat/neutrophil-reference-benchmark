"""Start two bounded local R workers, logging errors, with no visible console."""

import os
import subprocess
import sys
from contextlib import ExitStack
from datetime import datetime
from pathlib import Path

work = Path(__file__).resolve().parent
r = os.environ.get("RSCRIPT", "Rscript")


def run():
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        LANG="en_US.UTF-8",
    )
    for k in ("LC_ALL", "LC_CTYPE", "R_HOME"):
        env.pop(k, None)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    with ExitStack() as stack:
        ps = []
        for i in range(2):
            log = stack.enter_context((work / f"native_{stamp}_{i}.log").open("xb"))
            proc = subprocess.Popen(
                [str(r), "--vanilla", "native.R", str(i), "2"],
                env=env,
                cwd=work,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)
                | getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0),
            )
            ps.append(proc)
        status = [p.wait() for p in ps]
        print("Native workers", stamp, status)
        return int(any(status))


if __name__ == "__main__":
    sys.exit(run())
