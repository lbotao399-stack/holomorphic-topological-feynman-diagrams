"""Distinguished-vector filtrations in relative degrees three through five."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

q = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(q.parent / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, factor, mul, powers


@cache
def parts(n, h, least=1):
    if h == 0:
        return [()] if not n else []
    return [(i, *p) for i in range(least, n // h + 1) for p in parts(n - i, h - 1, i)]


def profiles(dim, degree):
    assert degree == 4 or (degree in (3, 5) and dim == 4)
    total = 18 - degree
    for h in (7, 8, 9):
        for r in range(3) if degree in (3, 4) else range(1, 5):
            for s in range(3 if dim == 3 else 1):
                for i in range(total + 1):
                    for y in parts(i, r):
                        for j in range(total + 1 - i):
                            for z in parts(j, s):
                                for x in parts(total - i - j, h - r - s):
                                    yield x, z, y


def counts(dim, n=19, degree=4):
    seen = set()
    ranks = Counter()
    for roots in combinations(range(n), dim):
        if sum(roots) % n or roots in seen:
            continue
        orbit = {tuple(sorted(k * i % n for i in roots)) for k in range(1, n)}
        seen.update(orbit)
        den = factor(n, roots)
        H = powers(n, 16, roots)
        E = powers(n, dim, roots, True)

        # The two marked colors carry scalar momentum jets. The ordinary
        # vectors are restricted to the common kernel of the fixed covectors.
        @cache
        def jet(a, mark, H=H):
            j = abs(a) + 1 - mark
            if j < 0:
                return [0] * n
            if a < 0:
                return H[j]
            if not j:
                return dual(H[1])
            return add(mul(H[j], dual(H[1])), H[j - 1], -1)

        @cache
        def adams(a, mark, k):
            out = [0] * n
            for i, w in enumerate(jet(a, mark)):
                out[i * k % n] += w
            return out

        @cache
        def wedge(a, m, x, y, H=H):
            if not m:
                return H[0] if x == y == 0 else [0] * n
            if m == 1:
                return jet(a, x + y)
            if x + y > m * (abs(a) + 1):
                return [0] * n
            out = [0] * n
            for k in range(1, m + 1):
                for i in range(x // k + 1):
                    for j in range(y // k + 1):
                        v = wedge(a, m - k, x - k * i, y - k * j)
                        if any(v):
                            out = add(
                                out, mul(v, adams(a, i + j, k)), 1 if k % 2 else -1
                            )
            assert all(t >= 0 and not t % m for t in out)
            return [t // m for t in out]

        @cache
        def slots(labels, x, y, H=H):
            if not labels:
                return H[0] if x == y == 0 else [0] * n
            a, m = labels[0]
            if len(labels) == 1:
                return wedge(a, m, x, y)
            out = [0] * n
            for i in range(x + 1):
                for j in range(y + 1):
                    left = wedge(a, m, i, j)
                    if not any(left):
                        continue
                    out = add(out, mul(left, slots(labels[1:], x - i, y - j)))
            return out

        sy = mul(den, E[2] if degree in (3, 5) else H[2] if dim == 4 else H[0])
        target = [
            [dual(mul(sy, mul(dual(E[i]), dual(E[j])))) for j in range(4)]
            for i in range(4 if degree in (3, 5) else 3)
        ]
        for x, z, y in profiles(dim, degree):
            labels = tuple(
                (a if not c else -a, b)
                for c, v in enumerate((x, z, y))
                for a, b in sorted(Counter(v).items())
            )
            # Extract the distinguished momentum weight 4 - (degree - len(y)).
            r = len(y) + 4 - degree
            s = len(z) + 2 if dim == 3 else 0
            value = 0
            # The second line is defined modulo the first. The cross
            # term subtracts one unit of k degree and adds one of u degree.
            for cross in range(2 if dim == 3 and r else 1):
                for i in range(r - cross + 1):
                    for j in range(min(3, s + cross) + 1):
                        w = slots(labels, r - cross - i, s + cross - j)
                        value += (-1) ** (i + j + cross) * sum(
                            a * b for a, b in zip(w, target[i][j], strict=True)
                        )
            ranks[x, z, y] += len(orbit) * value
        slots.cache_clear()
        wedge.cache_clear()
        jet.cache_clear()
        adams.cache_clear()
    assert len(seen) * n == comb(n, dim)
    for key, total in ranks.items():
        m, r = divmod(total, (n - 1) * n ** (dim - 2))
        assert not r and m >= 0, (dim, key, total, m, r)
        if m:
            yield key, m


def table():
    residual = Counter({(x, y): v for (x, z, y), v in counts(4)})
    groups = Counter()
    for (x, z, y), value in counts(3):
        residual[tuple(sorted(x + z)), y] -= value
        groups[len(y), len(z), len(x + z + y), x, z, y] += value
    for (x, y), v in residual.items():
        assert v >= 0, (x, y, v)
        if v:
            groups[len(y), 3, len(x + y), x, (), y] += v
    totals = Counter()
    for (r, s, h, x, z, y), n in groups.items():
        totals[r, h] += n
    assert [[totals[r, h] for h in (7, 8, 9)] for r in range(3)] == [
        [84976, 239020, 386011],
        [271384, 1129960, 2521759],
        [175003, 1046364, 3163426],
    ]
    return groups


def code(labels):
    return "".join(format(i, "X") for i in labels) or "-"


if __name__ == "__main__":
    groups = table()
    for (r, s, h, x, z, y), n in sorted(groups.items()):
        print(r, s, h, code(x), code(z), code(y), n)
