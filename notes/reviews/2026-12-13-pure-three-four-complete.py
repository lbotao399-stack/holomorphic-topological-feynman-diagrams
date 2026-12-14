"""One augmented matrix on all double poles, at the two reciprocal charge ratios."""

from pathlib import Path
import json, importlib.util
from math import factorial

spec = importlib.util.spec_from_file_location(
    "rank", Path(__file__).with_name("2026-12-13-pure-three-rank.py")
)
P = importlib.util.module_from_spec(spec)
spec.loader.exec_module(P)
from special_fourth import fourth


def slots(jets, count, previous=1):
    if not jets:
        yield ()
    elif count:
        for i in range(previous, jets + 1):
            for t in slots(jets - i, count - 1, i):
                yield (P.B(i),) + t


def words(h, n):
    for j in range(n - 1):
        for mark in ([P.G(j)] if j else []) + [P.Y(i, j) for i in (0, 1)]:
            for p in range(n - j - 1):
                for slot in slots(p, h - int(mark[0] != "c")):
                    for x in range(1 + (mark[0] == "s0"), n - j - p):
                        for y in range(1 + (mark[0] == "s1"), n - j - p - x + 1):
                            for jet in P.jets(x, y, n - j - p):
                                yield tuple(sorted(slot + (mark,) + jet))


def four(w):
    r = 8 - sum(k[0] == "B" or k[0].startswith("s") for k in w)
    x, y = P.poles(w)
    result = {}
    for a, b, weight in [(0, 0, 1 + x), (1, 1, y - 2 * x), (1, 2, x - y)]:
        if not weight:
            continue
        source = tuple(sorted(w + (P.B(),) * r + (P.X(0),) * a + (P.X(1),) * b))
        for v, c in fourth(source).items():
            u = tuple(k for k in v if not (k[0] in ("B", "p0", "p1") and k[2] == 0))
            if min(P.poles(u)) > 0:
                P.add(
                    result, u, c * P.Q(factorial(v.count(P.B())) * weight, factorial(r))
                )
    return result


def blocks():
    results = []
    for words0, h in ((words(4, 10), 4), (words(6, 8), 6), (P.basis(6, False), 8)):
        columns = []
        for w in words0:
            v = {(h, k): x for k, x in P.act(w, h).items()}
            if h >= 6:
                v.update({(h - 2, k): x for k, x in P.act(w, h, True).items()})
            if h == 8:
                v.update({(h - 4, k): x for k, x in four(w).items()})
            columns.append(v)
        results.append(columns)
        P.q0.cache_clear()
        P.q2.cache_clear()
    assert list(map(len, results)) == [5669, 1277, 35]
    return results


def solve(groups, b):
    lookup = {}
    pivots = {}
    dims = []
    for cols in groups:
        columns = [
            {lookup.setdefault(k, len(lookup)): f(b) for k, f in v.items() if f(b)}
            for v in cols
        ]

        # Use the packed integer row order and place rows from the highest count first.
        def clear(v):
            while v:
                p = max(v)
                if p not in pivots:
                    pivots[p] = v
                    return
                pivot = pivots[p]
                c = -v[p] / pivot[p]
                for k, val in pivot.items():
                    t = v.get(k, 0) + c * val
                    if t:
                        v[k] = t
                    else:
                        del v[k]

        for v in sorted(columns, key=len):
            clear(v)
        dims.append(len(pivots))
    return dims


def ghost_pair(b):
    weights = [
        P.act((P.G(j), P.X(0, d), P.X(1, e)), 6, True)
        for j, d, e in ((5, 1, 1), (4, 2, 1), (4, 1, 2))
    ]
    v = {k: P.t * f for k, f in weights[1].items()}
    for k, f in weights[2].items():
        P.add(v, k, -f)
    A = [P.act(w, 4) for w in P.basis(9, True)]
    old = P.rank(A, b)[0]
    new = P.rank(A + [weights[0], v], b)[0]
    assert (old, new) == (346 - int(b < 0), 348 - int(b < 0))
    return [old, new]


def main():
    rows = blocks()
    out = []
    for b in [P.Q(1, 2), P.Q(-1, 2)]:
        rank = solve(rows, b)
        assert rank == ([3980, 4789, 4816] if b > 0 else [3978, 4788, 4815])
        out.append(dict(b=str(b), total_ranks=rank, ghost_ranks=ghost_pair(b)))
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
