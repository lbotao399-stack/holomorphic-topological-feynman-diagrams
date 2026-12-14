"""Check two-direction thresholds with matrix-line kernels and cross products."""

import json
from pathlib import Path
from functools import cache
from itertools import combinations
from collections import Counter
from math import lcm, gcd, prod
from flint import fmpq as Q, fmpz as Z, fmpz_mat as M, fmpz_poly as P, nmod_poly as N

DIR = Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
p = 2147483629
pairs = list(combinations(range(16), 2))
triples = list(combinations(range(16), 3))


def load(name):
    return json.loads((DIR / name).read_bytes())


def matrix(d, n):
    def norm(v):
        den = lcm(*(int(q.q) for q in v))
        r = [int(den * q) for q in v]
        g = gcd(*r)
        return [z // g for z in r]

    K = norm([Q(c) for c in d["bare"][:n]])
    assert K[0]
    B = []
    for e in d["all_currents"]:
        y = norm([Q(t) for v in e for t in v[:n]])
        B.append([y[n * j : n * (j + 1)] for j in range(3)])
    A = [[[K[0] * v[j] - K[j] * v[0] for j in range(1, n)] for v in e] for e in B]
    return A, B


def det3(R):
    a, b, c = R
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def cross(x, y):
    return [x[i] * y[j] - x[j] * y[i] for i, j in combinations(range(3), 2)]


def linear(A, v):
    return [sum(x * y for x, y in zip(r, v)) for r in A]


def cubictest(A, B):
    f = det3([[P([x, y]) for x, y in zip(a, b)] for a, b in zip(A, B)])
    if f.degree() != 3 or not f.discriminant() or len(f.factor()[1]) != 1:
        return 0
    disc = f.discriminant()
    assert disc < 0 or not disc.is_square()
    return disc


def low(J):
    # J has one or two columns.
    if len(J[0][0]) == 1:
        return M([sum(z, []) for z in J]).rank() >= 2
    V = [[P(v) for v in e] for e in J]
    root = P([])
    for x, y in combinations(V, 2):
        for f in cross(x, y):
            root = root.gcd(f)
    if not any(f.degree() == 2 for x, y in combinations(V, 2) for f in cross(x, y)):
        return False
    assert root.degree() <= 1
    return root.degree() == 0


def check(d, r, fields, stats):
    A, B = matrix(d, r + 1)
    assert all(M(e).rank() == r for e in A)
    assert all(M(B[i] + B[j]).rank() == r + 1 for i, j in pairs)
    cols = [A, B]
    F = [[sum(e, []) for e in T] for T in cols]
    U = [[[[N([z % p], p) for z in v] for v in e] for e in T] for T in cols]

    @cache
    def rank(h, s):
        return M([F[h][j] for j in s]).rank()

    @cache
    def split(h, i, j):
        if rank(h, (i, j)) < 2:
            return False
        mask = tuple(k for k in range(16) if rank(h, (i, j, k)) == 2)
        key = d["index"], mask
        if key not in fields:
            y = cubictest(cols[h][i], cols[h][j])
            if not y:
                return False
            fields[key] = y
        return True

    @cache
    def line(h, i, j):
        x = N([0, 1], p)
        X, Y = U[h][i], U[h][j]
        L = [[v - x * u for u, v in zip(a, b)] for a, b in zip(X, Y)]
        if len(L[0]) == 4:
            a = [(-1) ** j * det3([a[:j] + a[j + 1 :] for a in L]) for j in range(4)]
            assert any(f.degree() == 3 for f in a)
            return [(N([], p), a)]
        answers = []
        for i, j in combinations(range(3), 2):
            a, b, c = cross(L[i], L[j])
            answers.append((det3(L), [c, -b, a]))
        return answers

    @cache
    def clear(h, i, j, k):
        u, v, w = [U[h][t] for t in (i, j, k)]
        q = N([], p)
        for f, a in line(h, i, j):
            q = q.gcd(f)
            for b in cross(linear(u, a), linear(w, a)):
                q = q.gcd(b)
            if not q.degree():
                break
        if q.degree() != 0:
            return False
        if len(u[0]) == 3:
            return bool(det3(u))
        inf = [N([int(z[3])], p) for z in a]
        return any(cross(linear(v, inf), linear(w, inf)))

    def obstruction(h, s):
        return any(clear(h, i, j, k) for k in s for i, j in [sorted(set(s) - {k})])

    good = set()
    for pair in pairs:
        a, b = pair
        if low((A[a], A[b])) if r < 3 else split(0, a, b):
            good.add(pair)
    win = [set() for _ in range(4)]
    for T in triples:
        if not any(e in good for e in combinations(T, 2)):
            if r == 2:
                assert not low([A[i] for i in T])
            if r == 3:
                assert rank(0, T) < 2
            continue
        real = True
        if r == 3:
            if rank(0, T) == 2:
                real = False
            else:
                assert obstruction(0, T), (d["index"], T, "A")
        win[0].add(T)
        if real:
            win[1].add(T)
        if r == 1:
            assert low([B[i] for i in T])
        elif r == 2 and rank(1, T) == 2:
            if any(split(1, i, j) for i, j in combinations(T, 2)):
                win[2].add(T)
            continue
        elif r == 3 and not real:
            if rank(1, T) == 2:
                continue
            a, b, k = next(
                (i, j, (set(T) - {i, j}).pop())
                for i, j in combinations(T, 2)
                if rank(0, (i, j)) == 2
            )
            f = M([F[0][e] for e in (a, b, k)]).transpose().nullspace()[0]
            w = [
                sum(f[i, 0] * B[e][j][0] for i, e in enumerate((a, b, k)))
                for j in range(3)
            ]
            g = M(
                [v + [x, 0] for v, x in zip(B[a], w)]
                + [v + [0, x] for v, x in zip(B[b], w)]
            )
            if not g.det():
                continue
        else:
            assert obstruction(1, T), (d["index"], T, "B")
        win[2].add(T)
        if real:
            win[3].add(T)
    stats[r] += 1
    return [good] + win


def main():
    K = load("kernels.json")
    tests = [set(pairs)] + [set(triples) for _ in range(4)]
    fields = {}
    stats = Counter()
    logs = []
    for name in (
        "first",
        "wheels",
        "wheel_r14",
        "wheel_r24",
        "wheel_r25",
        "prior",
        "wheel_r35",
    ):
        for d in load("first/" + name + ".json"):
            i = d["index"]
            r = int(K[i]["classification"][1])
            for left, right in zip(tests, check(d, r, fields, stats)):
                left.intersection_update(right)

        logs.append([name, len(fields), [len(z) for z in tests]])
    target = load("first/paired_directions.json")
    for li, actual in zip(
        tests,
        [target["pairs"]]
        + [target["triples"][k] for k in ("with_Q", "with_C", "alone_Q", "alone_C")],
    ):
        assert sorted(li) == list(map(tuple, actual))
    assert len(fields) == target["fields"]

    def descend(a, r):
        if len(a) == 1:
            d = a[0]
            assert r % d == 0
            other = r // d
            g = d.gcd(other)
            while g != 1:
                d //= g
                g = d.gcd(other)
            assert not d.is_square()
            return d.bit_length()
        half = len(a) // 2
        return min(descend(v, r % prod(v) ** 2) for v in (a[:half], a[half:]))

    D = [abs(q) for q in fields.values()]
    private = descend(D, prod(D))
    print(
        json.dumps(
            dict(
                rows=dict(sorted(stats.items())), stages=logs, private_min_bits=private
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
