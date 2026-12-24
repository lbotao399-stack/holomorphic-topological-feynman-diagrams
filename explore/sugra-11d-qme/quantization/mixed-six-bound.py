"""Uniform count-six reduction for the three even frame coefficients."""

import os
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, pairwise, product
from math import factorial
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
H = run_path(str(here / "mixed-positive-witt.py"))
A = H["alg"]
W = A["base"]


def systems(n, b, d):
    # d is bound before subtracting b.
    for a in range(b, n + 1):
        for s in range(n - a + 1):
            u = d - b - n + 2 * b + s
            if u < 0:
                continue
            for parent in product(*(range(i + 1) for i in range(1, a + 1))):
                h = sum(i == j for i, j in enumerate(parent, 1))
                q = n - a - s - h
                if q < 0 or u < a - h:
                    continue
                root = [0]
                A = [1] * (h + s + 1)
                B = [0] * (h + 1) + [1] * s
                C = Counter()
                offset = b - a * (a + 1) // 2 - a * s - h - s

                def edge(i, j, A=A, B=B, C=C):
                    if i == j:
                        A[i] += 1
                    else:
                        B[i] += 1
                        B[j] += 1
                        if i * j:
                            C[min(i, j) - 1, max(i, j) - 1] += 1

                active = set()
                for i, j in enumerate(parent, 1):
                    t = max(root) + 1 if i == j else root[j]
                    root.append(t)
                    A[t] -= 2 * int(i > b)
                    B[t] += 3 if i > b else F(3, 2)
                    if i != j:
                        offset += j
                        if j > 0:
                            B[t] -= 1
                        A[t] -= 1
                        active.add(t)
                    for p in range(1, i):
                        if i == j or p >= j:
                            edge(t, root[p])
                    for p in range(h + 1, h + s + 1):
                        edge(t, p)
                # Nonroots already received one power. Only the sum of the
                # extra powers at each root, including zero, affects the action.
                for v in H["comp"](u - a + h, len(active)):
                    aa = A.copy()
                    for t, r in zip(sorted(active), v, strict=True):
                        aa[t] -= r
                    tag = q, tuple(aa[1:]), tuple(B[1:]), tuple(sorted(C.items()))
                    yield tag, (b, offset, a, s)


def collect(n, d):
    t = defaultdict(set)
    for b in range(n + 1):
        for tag, entry in systems(n, b, d):
            t[tag].add(entry)
    return t


@cache
def partitions(k, lo=1):
    if not k:
        return ((),)
    return tuple((j,) + t for j in range(lo, k + 1) for t in partitions(k - j, j))


def universal():
    # Exact syzygy in weight 35 of the minimal resolution over U(Witt).
    # Only its images on one polynomial variable will be used.
    rel = None
    piv = {}
    for k in A["gon"](4):
        op = A["operators"](4, k)
        print("op", k, {r: len(t) for r, t in op.items()}, flush=True)
        for w in partitions(35 - k):
            y = {}
            z = {(k, w): 1}
            for r, trm in op.items():
                for u, c in trm.items():
                    for t, d in W["pbw"](u + w).items():
                        W["insert"](y, (r, t), c * d)
            W["pbw"].cache_clear()
            while y:
                j = min(y)
                f = y[j]
                if j in piv:
                    x, h = piv[j]
                    W["sub"](y, x, -f)
                    W["sub"](z, h, -f)
                else:
                    a = F(1, f)
                    piv[j] = (
                        {t: a * u for t, u in y.items()},
                        {t: a * u for t, u in z.items()},
                    )
                    break
            if not y:
                assert z and rel is None
                rel = z
    assert rel and len(piv) == 130
    print(
        "PBW columns, rank and relation support",
        sum(len(partitions(v)) for v in (9, 13)),
        len(piv),
        len(rel),
    )
    return rel


def verify(z):
    for k in (22, 26):

        def ev(n, k=k):
            r = 0
            for (m, w), t in z.items():
                if m != k:
                    continue
                d = n - 35
                for j in reversed(w):
                    t *= d + j + 3
                    d += j
                r += t
            return r

        h = [ev(n) for n in range(35, 35 + 35 - k + 1)]
        print("PBW target, weight-35 value", k, h[0])
        sign = h[0]
        assert sign
        while h:
            assert sign * h[0] >= 0
            h = [b - a for a, b in pairwise(h)]


def alt(v):
    return tuple(sorted(set(v))) == v


def basis(n, q, k, is_alt):
    return [i for i in A["basis"](n, q, k) if not is_alt or alt(i[1])]


class Alt(H["PositionTransfer"]):
    def column(self, q, key):
        out = {}
        for (k, v), coeff in super().column(q, key).items():
            if len(set(v)) < len(v):
                continue
            sg = (-1) ** sum(i > j for i, j in combinations(v, 2))
            u = (k, tuple(sorted(v)))
            row = out.setdefault(u, [0] * len(coeff))
            row.extend([0] * max(0, len(coeff) - len(row)))
            for i, c in enumerate(coeff):
                row[i] += sg * c
        for k, c in list(out.items()):
            while c and not c[-1]:
                c.pop()
            if not c:
                del out[k]
        return out


def pivot(transfer, q, K, m, prime=1009):
    """Choose a square minor by finite field reduction at one sample."""
    rows = {}
    cols = []
    for v in basis(transfer.n, q, K, isinstance(transfer, Alt)):
        row = {u: A["evaluate"](c, m) % prime for u, c in transfer.column(q, v).items()}
        while row:
            k = max(row, key=lambda a: (A["remainder"](a), a))
            h = row[k] % prime
            if not h:
                del row[k]
                continue
            if k not in rows:
                c = pow(h, -1, prime)
                rows[k] = {j: x * c % prime for j, x in row.items() if x % prime}
                cols.append(v)
                break
            for j, x in rows[k].items():
                row[j] = row.get(j, 0) - h * x
    return list(rows), cols


def rank(x, q, k, d):
    return len(pivot(x, q, k, d)[0]) if q else 0


def certificate(x, q, k):
    if not q:
        return (0, 0, k), set()
    rows, cols = pivot(x, q, k, 89)
    matrix = [[x.column(q, t).get(u, ()) for u in rows] for t in cols]
    deg = sum(map(A["remainder"], cols)) - sum(map(A["remainder"], rows))
    assert deg >= 0
    a = [
        A["determinant"]([[A["evaluate"](p, d) for p in row] for row in matrix])
        for d in range(k, k + deg + 1)
    ]
    diff = []
    for i in range(deg + 1):
        assert a[0] % factorial(i) == 0
        diff.append(a[0])
        a = [b - c for c, b in pairwise(a)]
    # Move the Newton coefficients by one step at a time. Only actual
    # integer zeros before the constant-sign range need a second rank test.
    zeros = set()
    for start in range(k, 129):
        if diff[0] and all(i * diff[0] >= 0 for i in diff):
            return (len(rows), deg, start), zeros
        if not diff[0]:
            zeros.add(start)
        diff = [u + v for u, v in pairwise(diff)] + [diff[-1]]
    raise AssertionError((x.a, x.b, q, k))


@cache
def transfers(tag, is_alt=False):
    q, a, b, c = tag
    if not a:
        return set(H["gon"](q))
    suffix = q, a[1:], b[1:], tuple(((i - 1, j - 1), w) for (i, j), w in c if i)
    if is_alt:
        assert len(set(a[1:])) == len(set(b[1:])) == 1
        assert not c or c == tuple(((0, j), c[0][1]) for j in range(1, len(a)))
    if not q and is_alt:
        assert len(a) == 4 and a[1:] == (1,) * 3 and b[1:] == (3,) * 3
        lower = 3
    else:
        lower = max(transfers(suffix), default=0)
    x = (Alt if is_alt else H["PositionTransfer"])(a, b, c)
    for k in range(lower, 32):
        middle = len(basis(len(a), q, k, is_alt))
        if middle and rank(x, q, k, 89) + rank(x, q + 1, k, 89) == middle:
            break
    else:
        raise AssertionError(tag)
    (out, za), (inc, zb) = certificate(x, q, k), certificate(x, q + 1, k)
    assert out[0] + inc[0] == middle
    bad = set()
    for d in sorted(set(range(k)) | za | zb):
        if d >= k and rank(x, q, k, d) + rank(x, q + 1, k, d) == middle:
            continue
        size = len(basis(len(a), q, d, is_alt))
        r = rank(x, q, d, d) + rank(x, q + 1, d, d)
        assert r <= size
        if r < size:
            bad.add(d)
    if is_alt:
        print(
            "Alternating suffix",
            tag,
            "K",
            k,
            "middle",
            middle,
            "minors",
            out,
            inc,
            "remaining",
            sorted(bad),
        )
    x.act.cache_clear()
    x.column.cache_clear()
    return bad


def positions(n, threshold):
    tags = collect(n, 16)
    cases = defaultdict(set)
    for tag, assignments in tags.items():
        q, a, b, c = tag
        if not a:
            degrees = set(H["gon"](q))
        elif q == 4:
            assert tag == (4, (1,), (2,), ())
            degrees = set(range(26, 35))
        elif not q and len(a) >= 4 and not c:
            assert a == (1,) * len(a) and len(set(b)) == 1
            assert all(s == len(a) for _, _, _, s in assignments)
            degrees = {len(a) * (len(a) - 1) // 2}
        else:
            alt = q + len(a) >= 5 or not q and len(a) == 4
            if alt:
                assert all(s >= len(a) - 1 for _, _, _, s in assignments)
            degrees = transfers(tag, alt)
        for D in degrees:
            for species, w, r, _s in assignments:
                if D - w >= threshold:
                    cases[D - w, species].add(r)
    print(
        "N tags assignments remaining-pairs",
        n,
        len(tags),
        sum(map(len, tags.values())),
        len(cases),
        flush=True,
    )
    for key, v in sorted(cases.items()):
        print(*key, *sorted(v))
    return cases


def ranks_marked(cases):
    tests = set()
    for n, rows in cases.items():
        for (m, b), r in rows.items():
            if 1 in r:
                assert b in (0, 1)
                weight = m - (1 - b)
                cap = 1 if weight >= 32 else 5
                for d in range(n):
                    tests.add((n - 1, weight, d, cap))
            if r - {1}:
                assert n == 6 and r - {1} == {2} and b <= 2 and m <= 29 - b
    text = "".join(" ".join(map(str, v)) + "\n" for v in sorted(tests))
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "ranks"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                str(here / "mixed-six-bound.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        cells = subprocess.run(
            [str(exe)], input=text, capture_output=True, text=True, check=True
        ).stdout.splitlines()
    print("Unmarked slots index degree cap middle outgoing incoming")
    for test, line in zip(sorted(tests), cells, strict=True):
        *data, total, out, inc = map(int, line.split())
        assert tuple(data) == test and out + inc == total
        print(line)
    print("Marked tests", len(tests))


def main():
    if not __debug__:
        raise RuntimeError("Assertions required.")
    verify(universal())
    for d in range(8):
        prod = 1
        for root in (12, 9, 4, 2, -1, -2, -3):
            prod *= d - root
        assert 428400 * A["value"](4, 22, 15, 1, 2, d) == prod
    tables = {n: positions(n, 22) for n in (4, 5, 6)}
    assert [len(tables[n]) for n in (4, 5, 6)] == [0, 7, 39]
    ranks_marked(tables)


if __name__ == "__main__":
    main()
