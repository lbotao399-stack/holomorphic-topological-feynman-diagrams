"""The K3,3 to K6 change of variables and removal of negative 45 powers."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json
from flint import fmpq as Q
from direct import gamma
from reduce import E, MOVES, canonical, check, identity

HERE = Path(__file__).resolve().parent


def original():
    doc = json.loads((HERE.parent / "six-core/two.json").read_bytes())["59"]
    assert doc["edges"] == [[8, 1], [6, 3], [1, 6], [1, 7], [2, 6], [2, 7], [2, 8], [3, 7], [3, 8]]
    return doc


def stars(a, b, r):
    u = (a + b + r - 26) // 2
    assert 26 + 2 * u == a + b + r and 0 <= u <= 6
    for i in range(u + 1):
        for j in range(u - i + 1):
            d = (13 + 2 * u - b - 2 * j, 13 + 2 * u - a - 2 * i, 13 - r + 2 * (i + j))
            h = Q(factorial(u), factorial(i) * factorial(j) * factorial(u - i - j))
            yield d, h * prod(map(gamma, d)) / prod(map(gamma, (a, b, r)))


def additions(v, r):
    assert sum(v) == 52 and all(0 < x < 13 for x in v)
    # a=18,b=36,c=16,e=17,f=26,g=27,h=28,i=37,j=38.
    beta = tuple(13 - x for x in v)
    a, b, c, e, f, g, h, i, j = beta
    assert all(u % 2 == (k >= 2) for k, u in enumerate(beta))
    s = 13 + g - r
    assert 0 < r < 13 + g and r % 2 == s % 2 == 0
    # All gamma factors omit sqrt(pi) at odd doubled arguments.
    factor = prod(map(gamma, beta)) / gamma(13)
    factor *= prod(map(gamma, (r, s, 13 - g))) / prod(map(gamma, (13 - r, 13 - s, g)))
    out = Counter()
    for A, x in stars(f, h, r):
        for B, y in stars(e, i, s):
            p = (c, A[2], j, B[2], a, b, B[0], A[0], A[1], B[1])
            q = p + tuple(26 - p[k] - p[(k - 1) % 4] - p[4 + k % 2] - p[6 + k] for k in range(4))
            q += (26 - sum(p[6:]),)
            if not valid(q):
                return {}
            check(q)
            out[canonical(q)] += factor * x * y
    return {p: t for p, t in out.items() if t}


def choices(v):
    _, _, _, e, f, g, h, i, _ = map(lambda x: 13 - x, v)
    for r in range(2, 13 + g, 2):
        s = 13 + g - r
        if min(f + h + r, e + i + s) >= 26:
            yield r, s, (f + h + r - 26) // 2, (e + i + s - 26) // 2


def valid(p):
    return (
        min(p[:4]) >= -3
        and min(p[4:14]) >= 0
        and max(p) < 13
        and all(p[E[i, j]] + p[E[i, k]] + p[E[j, k]] < 26 for i, j, k in combinations(range(6), 3))
    )


def laplacian(p, z, i):
    u = p[E[i, z]]
    assert p[14] < 0 and u >= 4
    other = [j for j in range(4) if j != i and p[E[i, j]]]
    assert max(p[E[i, j]] for j in other) < 11
    s = sum(p[E[i, j]] for j in other)
    q = list(p)
    q[14] += 2
    q[E[i, z]] -= 2
    for j in other:
        coeff = p[E[i, j]] * (s - 11)
        if coeff:
            t = q.copy()
            t[E[i, j]] += 2
            t[E[j, 9 - z]] -= 2
            yield tuple(t), Q(coeff, (u - 2) * (u - 13))
    for j, k in combinations(other, 2):
        t = q.copy()
        t[E[i, j]] += 2
        t[E[i, k]] += 2
        t[E[j, k]] -= 2
        t[E[i, 9 - z]] -= 2
        yield tuple(t), Q(-p[E[i, j]] * p[E[i, k]], (u - 2) * (u - 13))


def moves(p):
    for z in (4, 5):
        for i in range(4):
            if p[E[i, z]] < 4 or any(p[E[i, j]] >= 11 for j in range(4) if i != j):
                continue
            row = tuple(laplacian(p, z, i))
            if all(valid(t) for t, _ in row):
                yield (z, i), row


@cache
def path(p):
    if not valid(p):
        return None
    check(p)
    if p[14] >= 0:
        return (), ()
    for move, row in moves(p):
        if all(path(canonical(t)) is not None for t, c in row):
            return move, row
    return None


@cache
def step(p):
    res = path(p)
    if res is not None:
        return res
    if not valid(p) or p[14] >= 0:
        return None
    for x, y, j in MOVES:
        if y > j or p[E[x, j]] == p[E[x, y]]:
            continue
        try:
            row = Counter()
            for q, c in identity(p, x, y, j):
                row[canonical(q)] += c
        except AssertionError:
            # During discovery only, discard identities outside strict convergence.
            continue
        if row[p]:
            c = row.pop(p)
            if all(path(t) is not None for t, b in row.items() if b):
                return (x, y, j), tuple((t, Q(-b, c)) for t, b in row.items() if b)


def expansion(v):
    for params in choices(v):
        row = additions(v, params[0])
        if row and all(step(p) is not None for p in row):
            _, _, _, e, f, g, h, i, _ = (13 - j for j in v)
            r, s, x, y = params
            assert max(x, y) <= 4 and min(f, h) > 2 * x and min(e, i) > 2 * y
            yield params, row


def audit():
    cases = dict()
    for v, *_ in original()["rows"]:
        cases[tuple(v)] = list(expansion(v))
    assert len(cases) == 433 and all(cases.values())
    leaves = set()
    seen = {}

    def visit(p):
        if p in seen or p in leaves:
            return
        check(p)
        if p[14] >= 0:
            leaves.add(p)
            return
        move, row = step(p)
        if len(move) == 2:
            assert tuple(laplacian(p, *move)) == row
        else:
            raw = Counter()
            for q, c in identity(p, *move):
                raw[canonical(q)] += c
            c = raw.pop(p)
            assert row == tuple((t, Q(-b, c)) for t, b in raw.items() if b)
        for t, c in row:
            check(t)
            assert c
            visit(canonical(t))
        seen[p] = move

    for rows in cases.values():
        for params, row in rows:
            for p in row:
                visit(p)
    splits = Counter(k[2] + k[3] for k, _ in (rows[0] for rows in cases.values()))
    stats = dict(
        targets=len(cases),
        excess=dict(sorted(splits.items())),
        splits=sum(map(len, cases.values())),
        signed_convolutions=sum(max(k[:2]) > 13 for rows in cases.values() for k, _ in rows),
        negative_bonds=Counter(p[14] for p in seen),
        auxiliary_ibp=[(p, move) for p, move in seen.items() if len(move) == 3],
        positive_inputs=len(leaves),
        digest=sha256(str(sorted(leaves)).encode()).hexdigest(),
    )
    return cases, seen, stats


if __name__ == "__main__":
    print(json.dumps(audit()[2], indent=2))
