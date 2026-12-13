"""Repeat the full graph-65 reconstruction and its independent determinant line."""
import gzip
import contextlib
import sys
import json
from pathlib import Path

from original_57_61 import reconstruct, require, verify

if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "missing-core-scalar-20261209/case_065_polynomial.json.gz"
    archived = json.loads(gzip.decompress(path.read_bytes()))
    archived.pop("seconds", None)
    with contextlib.redirect_stdout(sys.stderr):
        fresh = reconstruct(65, threads=1)
    require(fresh == archived, "Reconstruction differs from original archive")
    print(json.dumps(verify(fresh), sort_keys=True, indent=2))
