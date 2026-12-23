"""Tail of the relative plane at weight 32."""

import os
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent.parent
library = run_path(str(BASE / "planar-chains.py"))


def main():
    columns, middle = library["integrated"](32)
    incoming = 0
    assert max(middle) == 16
    os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    with TemporaryDirectory() as tmp:
        chains = library["build"](tmp, "planar-chains")
        for n in (16, 15, 14):
            a = library["evaluate"](chains, 32, n)
            assert (a["weight"], a["degree"], a["columns"]) == (32, n, columns[n])
            outgoing = a["rank"] - columns[n] + middle[n]
            print(
                "degree",
                n,
                "integrated",
                middle[n],
                "incoming",
                incoming,
                "outgoing",
                outgoing,
                flush=True,
            )
            assert incoming + outgoing == middle[n]
            incoming = outgoing


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
