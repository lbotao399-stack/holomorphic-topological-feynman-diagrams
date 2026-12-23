import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

here = Path(__file__).resolve().parent
q = here.parents[2]
sys.path.insert(0, str(q.parent / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, factor, mul, powers


@cache
def parts(n, l, start):
    if l == 0:
        return [()] if n == 0 else []
    return [(i,) + p for i in range(start, n // l + 1) for p in parts(n - i, l - 1, i)]


def table(r, ds, n=19):
    seen = set()
    rank = Counter()
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(i * k % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
        den = factor(n, z)
        H = powers(n, 16, z)

        @cache
        def jet(t, j, H=H):
            if t == "x":
                return add(mul(H[j + 1], dual(H[1])), H[j], -1)
            return add(mul(H[j + 1], H[1]), H[j + 2], -1)

        @cache
        def wedge(t, j, m, H=H):
            if not m:
                return H[0]
            out = [0] * n
            for k in range(1, m + 1):
                a = [0] * n
                for l, w in enumerate(jet(t, j)):
                    a[l * k % n] += w
                out = add(out, mul(a, wedge(t, j, m - k)), 1 if k % 2 else -1)
            assert all(x >= 0 and x % m == 0 for x in out)
            return [x // m for x in out]

        @cache
        def slots(t, labels, H=H):
            if not labels:
                return H[0]
            m = labels.count(labels[0])
            return mul(wedge(t, labels[0], m), slots(t, labels[m:]))

        for d in ds:
            target = dual(mul(den, H[d]))
            w = 15 - 2 * r - d
            for h in range(max(0, 4 - 2 * r), min(w, 8 - r) + 1):
                for i in range(h, w + 1):
                    for x in parts(i, h, 1):
                        for b in parts(w - i, r, 0):
                            row = mul(slots("x", x), slots("b", b))
                            rank[d, h, x, b] += len(orbit) * sum(
                                u * v for u, v in zip(row, target)
                            )
    assert len(seen) * n == comb(n, 5)
    sums = Counter()
    for (d, h, x, b), val in sorted(rank.items()):
        u, v = divmod(val, (n - 1) * n**3)
        assert not v and u >= 0
        if u:
            assert d <= 7 and all(0 <= z <= 9 for z in x + b)
            print(
                f"{d} {h} {''.join(map(str, x)) or '-'} {''.join(map(str, b)) or '-'} {u}"
            )
            sums[d, h] += u
    print(sums, file=sys.stderr)


table(int(sys.argv[1]), [3, 5, 7, 9])
