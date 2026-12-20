"""Read only three public objects of the pinned supplement. No checkout writes or network."""

import argparse
import os
import subprocess
from hashlib import sha1
from pathlib import Path

COMMIT = "89c6476a8b36e419f9e6c550fc71c69989f712ef"
P14 = "certificates/ls_su3_P14_d2_cert.json.gz"
EXACT = "certificates/exact_runs_2026-11-12/"
LOG14 = EXACT + "LS_P14_exact.log"
LOG17 = EXACT + "LS_dP14_exact.log"
BLOBS = {
    P14: "61bfa5bb855dd00def5ad73ed1a27885a4c76c71",
    LOG14: "c1b998d2b360ba4f38032870d5919185bffde40a",
    LOG17: "6e7c3a415fb8a6a4babe95357f06d6a8d625d5e4",
}


def folder():
    p = argparse.ArgumentParser()
    p.add_argument(
        "checkout",
        type=Path,
        help="Local public quantum-lifts-results checkout containing " + COMMIT,
    )
    return p.parse_args().checkout


def read(repo, name):
    expected = BLOBS[name]
    data = subprocess.check_output(
        ["git", "-C", str(repo), "show", COMMIT + ":" + name],
        env={**os.environ, "GIT_NO_LAZY_FETCH": "1", "GIT_OPTIONAL_LOCKS": "0"},
    )
    key = sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest()
    if key != expected:
        raise ValueError(name)
    return data
