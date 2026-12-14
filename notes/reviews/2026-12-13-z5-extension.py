"""First tensors and one square on the further 8-to-9 charts."""

from importlib import import_module
import json
from pathlib import Path
import sys, gzip
from hashlib import sha256

e = import_module("2026-12-13-z5-end")
m = e.m
slots = {
    151: [21, 22, 23, 30, 31, 32, 39, 40, 41, 42, 43, 44, 46, 47],
    146: [21, 22, 23, 30, 31, 32, 39, 40, 41, 42, 43, 44, 46, 47],
}
e.u.SLOTS.update(slots)
e.d.selected = lambda i: ["11"]


class Archive(type(Path())):
    def read_bytes(self):
        if self.exists():
            return super().read_bytes()
        with gzip.open(str(self) + ".gz", "rb") as f:
            return f.read()


def reuse(f, expected):
    chart = json.loads((f / "check_chart.json").read_bytes())
    assert [d["slot"] for d in chart["slots"]] == list(expected)
    tests = []
    for d in chart["slots"]:
        slot = d["slot"]
        record = json.loads((f / f"check_{slot}.json").read_bytes())
        plane = json.loads((f / f"{slot}.plane.json").read_bytes())
        done = json.loads((f / f"{slot}.done.json").read_bytes())
        assert (
            record["slot"] == slot and record["euler"]["channels"] == done["channels"]
        )
        assert m.digest(sorted(plane)) == record["digest"] == done["plane_sha256"]
        assert record["rows"] == len(plane) == done["plane_rows"]
        # Re-sort the five dictionary keys without materializing each nested term.
        left, b = (f / f"{slot}.scalar.json").read_bytes().split(b'"terms":[')
        b, right = b.rsplit(b'],"denominator":')
        header = json.loads(left + b'"terms":[],"denominator":' + right)
        head = json.dumps(header, sort_keys=True, separators=(",", ":")).encode()
        left, right = head.split(b'"terms":[]')
        digest = sha256(left + b'"terms":[' + b + b"]" + right).hexdigest()
        assert digest == done["scalar_sha256"] == d["digest"]
        assert done["scalar_terms"] == d["terms"]
        tests.append(record)
    return chart, tests


def run(root):
    use = "--reuse" in sys.argv
    bank = None if use else m.base.calibrate()
    for i, S in slots.items():
        f, q = root / f"htf{i}", root / f"htfsq{i}"
        if use:
            first = reuse(f, S)
            chart, planes = reuse(q, ["11"])
            square = chart, planes[0]
        else:
            first = m.verify_scalar(f, i, S), [m.verify_one(f, j, bank) for j in S]
            square = e.d.verify_scalar(q, i), m.verify_one(q, "11", bank)
        yield finish(i, first, square)


def finish(i, first, square):
    ref = json.loads((m.base.BULK / f"unit_{i}.json").read_bytes())
    return e.verify(
        i, first, square, dict(index=ref["forest"]["index"], integral=ref["integral"])
    )


def quintics():
    """Evaluate on a simplex, avoiding univariate algebra and implicit fields."""
    from itertools import combinations
    from flint import nmod_mat as N

    p = 65537

    def mod(a):
        return int(a.p) * pow(int(a.q), -1, p) % p

    tests = []
    papers = json.loads((m.base.BULK / "direct_means.json").read_bytes())
    for doc in papers:
        i = doc["index"]
        data = json.loads((m.base.BULK / f"current_{i}.json").read_bytes())

        def row(v):
            return [mod(x) for x in e.u.vector(v)]

        J = row(data["bare"])
        assert J[0]

        def trim(v):
            a = row(v)
            return [(a[j] * J[0] - a[0] * J[j]) % p for j in range(1, 5)]

        A = [[trim(w) for w in data["currents"][j]] for j in doc["edges"]]
        vals = []
        for t in range(6):
            for s in range(6 - t):
                x = [[(a + t * b + s * c) % p for a, b, c in zip(*v)] for v in A]
                y = [int(N(x[:j] + x[j + 1 :], p).det()) for j in range(5)]
                z = [
                    int(N([r[:3] for r in sub], p).det()) for sub in combinations(x, 3)
                ]
                vals.append([h * b % p for h in (1, t, s) for b in y] + z)
        U = N([r[:15] for r in vals], p)
        G = N(vals, p)
        assert U.rank() == 11 and G.rank() == 21
        tests.append([i, U.rank(), G.rank()])
    return tests


if __name__ == "__main__":
    print(
        json.dumps(
            dict(graphs=list(run(Archive(sys.argv[1]))), quintics=quintics()), indent=1
        )
    )
