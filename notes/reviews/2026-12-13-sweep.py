"""Direct path-pair area restriction on both coordinates of all original graphs."""

import json, runpy, subprocess, tempfile
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE / "2026-12-13-bipolar.py"))
base = prior["ROOT"]
cert = prior["load"]("paired-extra/sweep.json")
pending = [
    json.loads(s) for s in (base / "paired/pending.jsonl").read_text().splitlines()
]
graphs = prior["load"]("census/graphs_10.json")


def encode(i, w):
    marks = [v + 10 for c in (0, 1) for v, k in enumerate(w) if k // 2 == c]
    edges = [
        x for chain in graphs[i]["chains"] for e in zip(chain, chain[1:]) for x in e
    ]
    return " ".join(map(str, marks + edges))


def compute():
    inputs = "\n".join(encode(i, w) for i, w, _ in pending)
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp) / "sweep"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        return subprocess.check_output(
            [str(binary)], input=inputs, text=True
        ).splitlines()


def check(rows):
    mass = []
    counts = Counter()
    digest = sha256()
    for (j, w, _), row in zip(pending, rows, strict=True):
        r = list(map(int, row.split()))
        lo, full, part, rej, rec = r
        counts.update(
            product=lo + full + part + rec,
            reciprocity=rec,
            nonpositive=lo,
            excluded=full,
            moment_cells=part,
            moment_excluded_millionths=rej,
            improved=int(full + rej > 0),
        )
        digest.update((json.dumps([j, w] + r, separators=(",", ":")) + "\n").encode())
        mass.append(F((lo + part) * 1000000 - rej, 720**2 * 1000000))
    assert counts == cert["counts"] and digest.hexdigest() == cert["digest"], (
        counts,
        digest.hexdigest(),
    )
    W, A = prior["weights"](pending, mass, cert)
    dual = [prior["dual"](W, A, h, cert["answers"][str(2 * h - 6)]) for h in (4, 5)]
    return dict(
        assignments=len(pending), counts=counts, digest=digest.hexdigest(), dual=dual
    )


if __name__ == "__main__":
    print(json.dumps(check(compute()), indent=2))
