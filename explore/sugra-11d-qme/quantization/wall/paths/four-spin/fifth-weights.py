"""Highest and horizontal multiplicities on the quadratic bracket kernels."""

from pathlib import Path
from runpy import run_path
from itertools import product, pairwise
import sys

base = Path(__file__).resolve().parent.parent / "coupled-nine"
M = run_path(str(base / "five-weights.py"))
target, gen, mu, eul = (M[k] for k in ("target", "gen", "mu", "eul"))


def pure(n):
    C, A = eul(n, 0)
    assert min(A.values()) >= 0
    for w in sorted(A):
        dims = [
            sum(
                mu(h, w) * k
                for g, F in C.items()
                if len(g) == n - r
                for h, k in F.items()
            )
            for r in range(5)
        ]
        k = sum(mu(h, w) * v for h, v in A.items())
        yield w, (*dims, k)


def inter(a, b):
    return all(x >= y for x, y in zip(a, b)) and all(x <= y for x, y in zip(a, b[1:]))


def polynomial(n, t):
    # Tensoring K_n with a divergence-free field.
    out = 0
    for h, c in gen(n, 0)[1].items():
        if not c:
            continue
        if inter(h, t):
            out -= c
        for i in range(5):
            if i < 4 and h[i] == h[i + 1]:
                continue
            a = list(h)
            a[i] += 1
            if inter(a, t):
                out += c
    return out


def horizontal():
    seen = set()
    for h in gen(4, 0)[0]:
        for v in product(*(range(i, j + 1) for i, j in pairwise(h))):
            for i in range(4):
                u = list(v)
                u[i] += 1
                if u == sorted(u):
                    seen.add(tuple(u))
    for v in sorted(seen):
        t = [target(j, v, 0, 0) for j in range(1, 5)]
        if t[-1][1] == 0:
            continue
        k = int(v == (0, 0, 0, 1))
        a = []
        for m, f in t:
            k = f - k
            assert 0 <= k <= m
            a.extend((m, k))
        yield v, t, a


def report():
    for n in range(2, 6):
        for w, d in pure(n):
            print(n, *w, *d)
    print(0)
    extra = check(True)
    print(len(extra))
    for w, m in extra:
        print(*w[1:], m)
    for v, t, a in horizontal():
        if v[0] >= -3 and max(7 + sum(v), -v[0], 2) <= (9 if v[0] > -2 else 6 + v[0]):
            print(*v, *a)


def check(quiet=False):
    support = 0
    exceptional = []
    low = 0
    for v, t, a in horizontal():
        for d in range(max(7 + sum(v), -v[0], 2), 10):
            w = (-d,) + v
            k3, k4 = t[2][1], t[3][1]
            h3 = polynomial(3, w)
            h4 = polynomial(4, w)
            assert 0 <= h3 <= k3 and 0 <= h4 <= k4
            if not h4:
                continue
            support += 1
            if v[0] > -2 or d - v[0] < 7:
                low += 1
            if h3 < k3:
                exceptional.append((w, t[2][0]))
                if not quiet:
                    print(w, "d3", h3, k3, "d4", h4, k4)
                assert d == -v[0] and h3 + 1 == k3
    if not quiet:
        print(
            "Highest weights",
            support,
            "complementary weights",
            low,
            "pole tests",
            len(exceptional),
        )
    return exceptional


if __name__ == "__main__":
    if len(sys.argv) > 1:
        check()
    else:
        report()
