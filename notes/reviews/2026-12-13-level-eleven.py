"""Full spin-eleven comparison on ordinary jets, with direct Wick signs and Coulomb cycle moments."""

from pathlib import Path
from itertools import combinations, permutations
from collections import Counter
from math import comb
from time import monotonic
import json, runpy, sys

t = monotonic()
DIR = Path(__file__).resolve().parents[2] / "explore/physics/3d-induced-level"
sys.path.insert(0, str(DIR))
from pure_bound import basis, plus, word, apply
from coulomb import by_derivatives
from flint import fmpq as Q

D = runpy.run_path(str(DIR.parents[2] / "notes/reviews/2026-12-13-special-fourth.py"))
assert D["tad"][(0, 0, 0, 0)] * 630 == 1


def show(*args):
    print(round(monotonic() - t, 3), *args, flush=True, file=sys.stderr)


def high(w, q):
    out = {}
    for size in (4, 5):
        for idx in combinations(range(len(w)), size):
            part = tuple(w[i] for i in idx)
            if any(k == 5 for k, d in part) or (size == 4 and any(k for k, d in part)):
                continue
            if size == 4:
                ds = tuple(d for k, d in part)
                if ds not in D["tad"]:
                    for p in set(permutations(ds)):
                        D["tad"][p] = D["tad"][(0, 0, 0, 0)] * by_derivatives(p)
            rest = tuple(L for i, L in enumerate(w) if i not in idx)
            sign = (-1) ** sum(
                w[i][0] >= 3 and w[j][0] >= 3
                for i in idx
                for j in range(i)
                if j not in idx
            )
            for h in range(2):
                for m, c in D["contracted"](part, 4, h, size == 4).items():
                    word(
                        out, m + rest, sign * Q(c.numerator, c.denominator) * q[h] ** 5
                    )
    return out


def count(w):
    return sum(k in (0, 3, 4) for k, d in w)


def pivots(columns):
    tot = Counter(k for v in columns for k in v)
    idx = {
        k: i for i, k in enumerate(sorted(tot, key=lambda v: (count(v), -tot[v], v)))
    }
    piv = {}
    for raw in sorted(columns, key=lambda v: (max(map(count, v), default=0), len(v))):
        col = {idx[k]: c for k, c in raw.items()}
        while col:
            k = max(col)
            if k not in piv:
                piv[k] = col
                break
            v = piv[k]
            plus(col, v, -col[k] / v[k])
    return Counter(count(k) for k, i in idx.items() if i in piv)


def rank(columns):
    return sum(pivots(columns).values())


def levels(q):
    stats = {}
    for r in range(3, 7):

        def matter(w):
            z = {}
            for m, c in apply({w: 1}, q).items():
                assert m[-1][0] == 5
                n = m[-1][1] - 1
                for i in (1, 2):
                    for d in range(n + 1):
                        word(
                            z,
                            m[:-1] + ((i, d), (i + 2, n - d)),
                            c * comb(n, d) * q[i - 1],
                        )
            return z

        C = [matter(w) for w in basis(r, r, 11) if all(k in (1, 2, 3, 4) for k, d in w)]
        d = rank(C)
        stats[r] = len(C), d
        if r > 3:
            assert len(C) - d - stats[r - 1][1] == 3 * int(r == 4)
    return stats


def raw(q):
    stats = {}
    pending = {}
    for a in range(12):
        for r in range(6, 1, -1):
            if r == 2 and a < 8:
                continue
            C = {w: apply({w: 1}, q) for w in basis(a, r, 11)}
            if r == 3 and 0 <= a <= 6:
                pending[a] = C
            else:
                stats[r, a] = (len(C), rank(C.values()))
    runs = []
    for start, end in ((1, 5), (0, 4), (4, 6)):
        columns = []
        for a in range(start, end + 1, 2):
            for w, v in pending[a].items():
                out = v.copy()
                if a > start:
                    out.update(apply({w: 1}, q, "two"))
                if a == start + 4:
                    out.update(high(w, q))
                columns.append(out)
            ps = pivots(columns)
            d = ps[a]
            if (3, a) in stats:
                assert stats[3, a] == (len(pending[a]), d)
            stats[3, a] = (len(pending[a]), d)
            runs.append(
                [
                    start,
                    a,
                    len(columns),
                    sum(ps.values()),
                    [ps[x] for x in range(a, start - 1, -2)],
                ]
            )
            show(q, runs[-1])
    assert [u[3] for u in runs] == [46, 1118, 1679, 0, 424, 1442, 1016, 1245]
    assert runs[2][4] == [560, 1070, 49] and runs[5][4] == [1016, 425, 1]
    for r in range(3, 7):
        for a in range(8 if r == 3 else 0, 12):
            n, v = stats[r, a]
            h = n - v - stats[r - 1, a][1]
            assert h == ({0: 1, 1: 3, 2: 1, 4: 3}.get(a, 0) if r == 4 else 0)
    return dict(
        q=q,
        matter=levels(q),
        intervals=runs,
        blocks={f"{r},{a}": v for (r, a), v in sorted(stats.items()) if v[0]},
    )


if __name__ == "__main__":
    dims = [sum(1 for a in range(12) for _ in basis(a, r, 11)) for r in range(7)]
    assert dims == [56, 985, 4424, 7031, 4420, 1033, 63]
    results = [raw((1, b)) for b in (3, -3, 2, -2)]
    print(json.dumps(dict(dimensions=dims, results=results), indent=1))
