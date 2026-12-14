"""Independent real obstruction along lines by solving the full matrix twice."""

from importlib import import_module
from itertools import combinations
from pathlib import Path
import json, sys
from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z

w = import_module("2026-12-13-w5-support")


def verify(witnesses, archive=None):
    charts, _, legends = w.inputs()
    S = list(combinations(range(16), 5))
    trace = []
    for i, d, C, G in charts:
        if d == 3:
            old = len(S)
            S = [s for s in S if Z([C[j] for j in s]).rank() >= 4]
            if len(S) < old:
                trace.append((i, len(S)))
    assert len(S) == 542, trace
    keys = set(S)
    C = {i: c for i, d, c, g in charts if d == 3}
    src = {}
    for name in ["wheels", "prior", "wheel_r35"]:
        path = w.FIRST / f"{name}.json"
        if path.exists():
            src.update({r["index"]: r for r in w.w.read(path)})
    data = []
    for i, batches in sorted(witnesses.items()):
        i = int(i)
        if i not in src:
            src[i] = w.w.read(archive / str(i) / "wheel.json")
        values = src[i]["all_currents"]
        assert src[i]["index"] == i
        rows = [M([[Q(s) for s in v] for v in z]) for z in values]
        saved = []
        for t, s, r1, r2 in batches:
            keys.remove(tuple(t))
            assert Z([C[i][j] for j in t]).rank() == 4
            assert len(s) == 4 and set(s) < set(t)
            (missing,) = set(t) - set(s)
            assert M([r1, r2]).rank() == 2

            def evaluate(r):
                B = [(M([r]) * Y).entries() for Y in rows]
                A = M([B[j] for j in s])
                return A.det(), M([B[missing]]) * A.inv()

            d1, h1 = evaluate(r1)
            d2, h2 = evaluate(r2)
            assert h1 == h2 and d1 * d2 < 0
            saved.append((t, s, r1, r2, list(map(str, h1.entries())), int(d1 > 0)))
        data.append(dict(index=i, count=len(saved), digest=w.w.digest(saved)))
    assert not keys
    return dict(trace=trace, lines=data)


if __name__ == "__main__":
    print(
        json.dumps(
            verify(
                w.w.read(w.FIRST / "five_spokes.json")["cuts"],
                Path(sys.argv[1]) if len(sys.argv) > 1 else None,
            ),
            indent=1,
        )
    )
