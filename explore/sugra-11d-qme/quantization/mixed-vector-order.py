"""Check the horizontal linear complex and the loop filtration."""

from itertools import combinations

import sympy as sy

P = 1009


def powers(k, n=4):
    if n == 1:
        if k >= 0:
            yield (k,)
        return
    for v in range(k + 1):
        for r in powers(k - v, n - 1):
            yield (v,) + r


def basis(k, p):
    for m in powers(k):
        for form in combinations(range(4), p):
            yield {(m, form): 1}


def differential(u, radial=False):
    # d or exterior multiplication by dq on four-variable polynomials.
    out = {}
    for (m, form), v in u.items():
        for i in range(3 if radial else 4):
            if i in form or not (radial or m[i]):
                continue
            a = m[:i] + (m[i] + (1 if radial else -1),) + m[i + 1 :]
            w = a, tuple(sorted((i,) + form))
            s = (-1) ** sum(j < i for j in form)
            out[w] = out.get(w, 0) + v * s * (1 if radial else m[i])
    return {k: v for k, v in out.items() if v}


def rank(cols):
    pivots = {}
    for c in cols:
        c = c.copy()
        while c:
            k = min(c)
            a = c[k] % P
            if not a:
                del c[k]
            elif k not in pivots:
                pivots[k] = {i: v * pow(a, -1, P) % P for i, v in c.items()}
                break
            else:
                for i, v in pivots[k].items():
                    q = (c.get(i, 0) - a * v) % P
                    if q:
                        c[i] = q
                    else:
                        c.pop(i, None)
    return len(pivots)


def horizontal():
    print("Horizontal k, dimensions, ranks, residual dimensions modulo", P)
    for k in range(-1, 9):
        spaces = [
            list(basis(k, 0)),
            [differential(x) for x in basis(k + 1, 1)],
            [differential(x) for x in basis(k + 2, 2)],
            list(basis(k + 2, 4)),
        ]
        dims = [rank(V) for V in spaces]
        arrows = []
        for i, V in enumerate(spaces[:-1]):
            cols = [differential(differential(x) if i == 0 else x, True) for x in V]
            assert all(not differential(x) for x in cols)
            assert all(not differential(x, True) for x in cols)
            assert rank(spaces[i + 1] + cols) == dims[i + 1]
            arrows.append(rank(cols))
        h = [a - b - c for a, b, c in zip(dims, [0] + arrows, arrows + [0])]
        assert h == [int(k % 2 == 0), 0, k % 2, 1]
        if k == 0:
            assert arrows[1] == 6
        if k == 1:
            assert dims[1] == 20 and arrows[:2] == [4, 16]
            print("First jet with six z-linear forms", dims[1] + 6, arrows[1] + 6)
        print(k, dims, arrows, h)


def estimates():
    j, w, z = sy.symbols("j w z")
    n = 2 * j + 1
    p = (10 * j + 2 * n + w) / 2
    q = sy.expand((p + 2 * w - n) / 5 - z)
    assert sy.expand(n + w - 2 * q) == 1 + 2 * z
    print("Cost gain", sy.expand(n + w - 2 * q))
    s, t, r = sy.symbols("s t r")
    assert sy.expand((2 * s + 1) + (2 * t + 1) - 1) == 2 * (s + t) + 1
    assert sy.expand(1 + 4 * s - 2 * r - 2 * (2 * s + 1 - r)) == -1
    print("Lower bound on three times vector-count gain", -1)
    for loops in range(0, 101, 2):
        for removed in range(loops + 2):
            lower = (1 + 2 * loops + removed + 2) // 3
            assert lower >= removed
            lower += int((lower - removed) % 2 == 0)
            assert lower >= removed + 1
    print("Odd increments through 100 loops pass")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    horizontal()
    estimates()
