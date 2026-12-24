"""Finite checks for the ordinary source, with all spin-edge choices."""

from collections import Counter
from itertools import product


def add(*terms):
    out = Counter()
    for a in terms:
        out.update(a)
    return {w: n for w, n in out.items() if n}


def mul(a, b):
    return add(*({x + y: i * j} for x, i in a.items() for y, j in b.items()))


def neg(a):
    return {w: -n for w, n in a.items()}


def comm(a, b):
    return add(mul(a, b), neg(mul(b, a)))


def signs():
    delta, t, u = (dict([(c, 1)]) for c in "dTU")
    j = mul(delta, delta)
    n = neg(add(mul(delta, t), mul(t, delta)))
    m = neg(add(mul(delta, u), mul(u, delta), mul(t, t)))
    assert comm(delta, n) == comm(t, j)
    assert comm(delta, m) == add(comm(n, t), comm(u, j))
    print("square", sorted(comm(delta, n).items()), sorted(comm(delta, m).items()))
    # In d_S Delta the first two terms come from the respective
    # -G d_S, the last from the subtracted W.
    assert not add({"GU": -1}, {"GN": -1, "GU": 1}, {"GN": 1})


def cuts():
    for jacobi in (False, True):
        rows = Counter()
        for edges in product((0, 1), repeat=6):
            d = edges[-1] + edges[0]
            for i in range(1, 6) if jacobi else (None,):
                if jacobi and not (edges[i - 1] and edges[i]):
                    continue
                sites = [v for v in range(1, 6) if v != i]
                n = sum(edges[v - 1] != edges[v] for v in sites)
                for k in (0, 1, 2, 3):
                    if d > 2 * k or 2 * k - d + n + 2 * jacobi != 4:
                        continue
                    # The six-spinor reduction always leaves a whole pair.
                    if k == 3:
                        assert not jacobi and d == 2 and n == 0
                    if k == 2:
                        if jacobi:
                            assert d == 2
                        if d == 2:
                            assert len(sites) - n == 3 + jacobi
                    if k == 1 and jacobi:
                        assert d >= 1
                    if k in (1, 2) and d >= k:
                        assert 2 - d <= 1
                        if k == 2:
                            assert 2 - d == 0
                    rows[k, d, n] += 1
        print("Jacobi" if jacobi else "ordinary", sorted(rows.items()))
    assert [
        (k, d)
        for k in range(4)
        for d in range(2)
        if d <= 2 * k and 2 * k + 4 - 2 * d == 4
    ] == [(0, 0), (1, 1)]


def support():
    rows = []
    for s in (5, 4, 3):
        row = []
        for lost in (0, 1):
            untouched = 2 * (s - lost) + 4 * (s == 3 and lost == 1)
            local, contact = 22 - 7 - untouched, 26 - 7 - untouched
            assert local <= 9 and contact <= 13
            row += [local, contact]
        rows.append(row)
    assert rows == [[5, 9, 7, 11], [7, 11, 9, 13], [9, 13, 7, 11]]
    print("local and contact", rows)
    assert 1 + 3 * (7 - 1) == 19
    for x, i, j, k, m in product(range(6), range(5), range(4), range(3), range(2)):
        n = x + 2 * i + 3 * j + 4 * k + 5 * m
        if n <= 9 and x + i + j + k + m >= 7:
            assert n % 2 == 1 and j + m < 2
    # First resolution family. Its excess plus closed letters
    # is q-17+m. No cycles or ordinary odd words of length >=3.
    candidates = []
    for r in range(3):
        assert 3 * (9 - r) - 10 > 10 - r
        for q, m in product(range(r, 11), range(9)):
            e = q - 17 + m
            if e < 0:
                continue
            assert e <= 1
            if m <= 5 + r:
                candidates.append((q, m, r))
                assert m - 5 >= 2 and 2 * m - 3 > 0 and 2 * (5 + r) < 17
    assert candidates == [(10, 7, 2)]
    assert min(m for m in range(9) if 17 - m <= 9) > 5
    print("test-label insertion", candidates)


def residues():
    # Up to 22 active labels and 57 spatial derivatives in the
    # principal-part source. Test both positive and negative orders.
    total = 0
    for d, u in product(range(45), range(58)):
        for j in range(-46, d + 2 * u + 2):
            g = d - j + 2 * u
            ends = 17 - d + j
            if g > 6:
                continue
            assert ends == 17 - g + 2 * u
            assert ends % 2 or (ends > 10 and ends // 2 - u >= 6)
            total += 1
    for d, u in product(range(6), range(3)):
        if d + 2 * u <= 5:
            for bridges in range(d + 1):
                j = -bridges - 1
                other = d - bridges
                assert other - j + 2 * u <= 6
                assert 17 - other + j == 16 - d
    print("signed end tests", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    signs()
    cuts()
    support()
    residues()
