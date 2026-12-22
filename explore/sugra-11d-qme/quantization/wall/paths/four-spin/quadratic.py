"""One quadratic vector, all current jets. See quadratic.md."""

import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

data = run_path(str(Path(__file__).with_name("vector.py")))
profiles = data["profiles"]
rho = data["TARGET"]
P = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
assert __debug__ and P in (1009, 1013)


def bounds(s, r, q=17, fiber=None, shift=0, rho=rho):
    qc = 2 * s + 4 * r
    for beta in range(14 - q if fiber is not None else 0, q + 5):
        for h in (fiber,) if fiber is not None else range(4):
            if h >= 2 and beta >= 2:
                continue
            t = 5 - h - s - r
            for x in profiles(beta, q, h <= 1, rho, qc, extra=None, shift=shift):
                _j, _k2, _k3, n, E, M, _W, _Z, y, V, _H, _d, _G, _z, _rows, a, _g = x
                if n > 5 * h:
                    continue
                u = n - int(fiber is None and beta == 1 and h == 3)
                if u < 0 or E - qc > 4 * M:
                    continue
                for i in range(t):
                    size = i + 1
                    boxes = (
                        sum(a[:size])
                        + min(u, h * size)
                        + min(y, size)
                        + V
                        + min(M * size, M + E - qc)
                        + s
                        + r * min(3, size)
                    )
                    width = a[i] + M + min(u, h) + bool(y) + V + s + r
                    if boxes < sum(rho[-t : 5 - t + size]) or width < rho[-t + i]:
                        break
                else:
                    yield beta, h, x


def check_profiles():
    for qc in range(2, 10, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            if (s, r) == (2, 0):
                assert not list(bounds(s, r, 17, fiber=1))
                assert not list(bounds(s, r, 18, fiber=0))
            elif (s, r) != (1, 0):
                assert not list(bounds(s, r))
    print("A two D: q17 all fibers, q18 generic fiber empty")
    print("A all positive current types except one D: empty")
    a0 = list(bounds(1, 0))
    assert len(a0) == 11
    cases = Counter()
    for b, h, x in a0:
        j, k2, _k3, n, E, M, W, Z, y, V, H, _d, _G, _z, rows, a, g = x
        assert h == 3 and j == 0
        if (V and not M) or W:
            assert H == 0 and g == (0, 0) and rows == (0, 1, 2, 3, 4) and a[-1] == a[-2]
            if W:
                assert (W, M, Z, V, E, k2) == (1, 1, 0, 0, 3, 0) and a == (2,) * 5
            continue
        assert not V
        T = sum(a) + y + M + E - 2 - (17 - n)
        cases[b, n, T] += 1
        assert a[0] + bool(y) + M + min(n - b, 3) + 1 == 7
        print("A b,n,T", b, n, T, "alpha", a, "y M", y, M)
    assert cases == {(0, 4, 1): 1, (0, 2, 2): 1, (1, 4, 0): 1, (1, 3, 1): 2}
    assert not any(b == 0 and x[3] == 2 for b, h, x in bounds(1, 0, shift=1))
    print("one D", len(a0), "profiles,", sum(cases.values()), "after the marked map")


def add(d, i, x):
    d[i] = (d.get(i, 0) + x) % P
    if not d[i]:
        del d[i]


def pivot(a, L):
    while a:
        i = max(a)
        t = a[i]
        if i not in L:
            L[i] = {k: v * pow(t, -1, P) % P for k, v in a.items()}
            return
        for k, v in L[i].items():
            add(a, k, -t * v)


def span(w):
    return product(*(combinations(range(3 * i, 3 * i + 3), a) for i, a in enumerate(w)))


def first(w):
    # K tensor one mixed omission and seven pure entries.
    L = {}
    dim = 0
    for i in range(5):
        W = tuple(a + (j == i) for j, a in enumerate(w))
        if min(W) < 0 or max(W) > 3:
            continue
        for y in span(W):
            Y = sum(y, ())
            for k, a in product(range(2), repeat=2):
                dim += 1
                h = i * 2 + a
                out = {}
                if k == a:
                    add(out, (-1, i, Y), 1)
                for j, b in product(range(5), range(2)):
                    x = 3 * j + b + k
                    v = 2 * j + b
                    if x in Y or v == h:
                        continue
                    S = tuple(sorted(Y + (x,)))
                    V = tuple(sorted((h, v)))
                    add(out, (0, V, S), (-1) ** (sum(y < x for y in Y) + (h < v)))
                pivot(out, L)
    return dim, len(L)


def second(w):
    # Spin two, two spatial omissions and five pure entries.
    L = {}
    dim = 0
    for z in combinations(range(5), 2):
        W = tuple(a + (j in z) for j, a in enumerate(w))
        if min(W) < 0 or max(W) > 3:
            continue
        for y in span(W):
            Y = sum(y, ())
            for k in range(5):
                dim += 1
                out = {}
                for j in range(5):
                    if j in z:
                        continue
                    zz = tuple(sorted(z + (j,)))
                    for s, c in enumerate([4 - k, 2 * k - 4, -k]):
                        x = 3 * j + s
                        if x in Y or not c:
                            continue
                        S = tuple(sorted(Y + (x,)))
                        add(
                            out,
                            (k + 1 - s, zz, S),
                            c * (-1) ** (sum(y < x for y in Y) + sum(y < j for y in z)),
                        )
                pivot(out, L)
    return dim, len(L)


def check_ranks():
    for degree, fn in ((6, first), (3, second)):
        print("entry minus omission weight", degree)
        for w in combinations_with_replacement(range(-1, 4), 5):
            if sum(w) != degree or w[2 - int(degree == 6)] < 0:
                continue
            dim, rank = fn(w)
            if not dim:
                continue
            nullity = 0 if min(w) < 0 else sum(1 for _ in span(w))
            assert dim - rank == nullity
            print(w, dim, rank, nullity)


if __name__ == "__main__":
    check_profiles()
    check_ranks()
