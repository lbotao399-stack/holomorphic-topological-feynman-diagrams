"""Classify the first tetrahedral zeros without a Gram determinant recurrence."""

from pathlib import Path
from itertools import permutations, combinations
from functools import lru_cache
from hashlib import sha256
from math import factorial, prod
from flint import fmpq
import sys, json

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore"
        / "nonSP"
        / "verify"
        / "full_ward"
    ),
)
import wheel_angular, wheel_residues

edges = list(combinations(range(5), 2))
perms = [
    [edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges]
    for p in permutations(range(5))
]


def canonical(M):
    for e in perms:
        for i, j in enumerate(e):
            if M[j] > M[i]:
                return False
            if M[j] < M[i]:
                break
    return True


def forms(n):
    for a in range(n + 1):
        for b in range(a + 1):
            for c in range(b + 1):
                d = 2 * n - a - b - c
                if not 0 <= d <= c:
                    continue
                for x in range(a + 1):
                    for y in range(a + 1):
                        z = 2 * n - a - x - y
                        f = n + d - x - y
                        g = 2 * n - b - x - f
                        h = 2 * n - c - y - f
                        if min(z, f, g, h) < 0 or max(z, f, g, h) > a:
                            continue
                        M = (a, b, c, d, x, y, z, f, g, h)
                        if canonical(M):
                            yield M


def chart(M, h, x, y, z):
    def a(i, j):
        return 1 + M[edges.index(tuple(sorted((i, j))))]

    return (a(y, z), a(x, z), a(x, y)), (a(h, z), a(h, x), a(h, y))


@lru_cache(maxsize=None)
def derivatives(q):
    P = wheel_angular.multiplicity(q)
    d = P.derivative()
    dd = d.derivative()
    return {i: (d(i), dd(i)) for i in range(-q + 2, q - 1)}


@lru_cache(maxsize=None)
def top(q, N):
    # Only depth three and depth two can survive the zero of M.
    d = derivatives(q)
    A, B = {}, {}
    for i, h in enumerate(N):
        if h < 2:
            continue
        u = fmpq(1, prod((i - j) ** k for j, k in enumerate(N) if i != j))
        if h == 3:
            A[i] = u
            B[i] = -u * sum(fmpq(k, i - j) for j, k in enumerate(N) if i != j)
        else:
            assert h == 2
            B[i] = u
    return (-1) ** sum(N) * sum(
        (
            u * v * (6 * d[i - j][0] if h == 2 else -3 * d[i - j][1])
            for i, u in A.items()
            for h, D in ((2, B), (3, A))
            for j, v in D.items()
        ),
        fmpq(0),
    )


def coefficient(q, spoke, rim):
    # Normalize independently of the integral chart.
    N, t = wheel_residues.indices(spoke, rim, q)
    value = top(q, N) * t
    u = (
        value
        * factorial(q - 1)
        * factorial(2 * q - 3)
        / (6 * prod(factorial(i - 1) for i in spoke + rim))
    )
    assert u.denominator == 1
    return int(u)


def dual(M, n, i):
    return tuple(
        (
            v
            if i in uv
            else n - M[edges.index(tuple(sorted(set(range(5)) - {i} - set(uv))))]
        )
        for v, uv in zip(M, edges)
    )


def mass(M):
    return prod(factorial(x) for x in M)


def survey(n):
    q = n + 2
    count = 0
    labelled = 0
    squares = 0
    zeros = []
    H = sha256()
    for M in forms(n):
        assert all(
            sum(x for x, e in zip(M, edges) if i in e) == 2 * n for i in range(5)
        )
        v = coefficient(q, *chart(M, 0, 1, 2, 3))
        for i in range(5):
            V = sorted(set(range(5)) - {i})
            assert v == coefficient(q, *chart(M, *V))
            K = dual(M, n, i)
            assert mass(M) * v == mass(K) * coefficient(q, *chart(K, *V))
        H.update(json.dumps([M, v]).encode())
        count += 1
        orbit = 120 // sum(
            all(M[i] == M[j] for i, j in enumerate(e)) for e in perms
        )
        labelled += orbit
        squares += orbit * v * v
        if not v:
            zeros.append(M)
    print(n, count, labelled, len(zeros), file=sys.stderr, flush=True)
    return (
        dict(
            q=q,
            orbits=count,
            labelled=labelled,
            squares=str(squares),
            zero_count=len(zeros),
            digest=H.hexdigest(),
        ),
        zeros,
    )


def verify(q, M):
    rows = []
    for removed in range(5):
        vertices = sorted(set(range(5)) - {removed})
        values = set()
        count = 0
        candidates = []
        for order in permutations(vertices):
            spoke, rim = chart(M, *order)
            assert (
                min(spoke + rim) > 0
                and max(spoke + rim) < q
                and sum(spoke + rim) == 3 * q
            )
            val = wheel_residues.integrate(spoke, rim, q)
            assert set(val) == {0} and val[0] > 0
            values.add(val[0])
            count += 1
            candidates.append((prod(rim), order, spoke, rim))
        assert count == 24 and len(values) == 1
        _, order, spoke, rim = min(candidates)
        raw = wheel_angular.integrate(spoke, rim, q)
        assert raw == val
        rows.append(
            dict(
                omitted=removed, order=order, spoke=spoke, rim=rim, rational=str(val[0])
            )
        )
    return dict(labels=M, charts=rows)


if __name__ == "__main__":
    data = []
    charts = []
    for n in range(18):
        record, zeros = survey(n)
        data.append(record)
        if n < 17:
            assert not zeros
        else:
            assert len(zeros) == 6
        charts.extend(verify(n + 2, M) for M in zeros)
    pairs = {}
    for i, M in enumerate(zeros):
        assert len(set(tuple(M[j] for j in p) for p in perms)) == 120
        for c in charts[i]["charts"]:
            K = dual(M, 17, c["omitted"])
            j = zeros.index(max(tuple(K[z] for z in p) for p in perms))
            assert i != j
            c["partner"] = j
            pairs[i, j] = c["rational"]
    assert len(pairs) == 30 and len(set(pairs.values())) == 15
    assert all(pairs[v, u] == x for (u, v), x in pairs.items())
    print(json.dumps(dict(survey=data, zeros=charts), indent=1))
