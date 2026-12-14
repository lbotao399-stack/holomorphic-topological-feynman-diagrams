"""Joint weight twenty-three on core 28 by polynomial first differences."""

from collections import Counter
from math import prod
from fractions import Fraction
from functools import cache
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx
from extreme import (
    LABELS,
    GRAPHS,
    IDX,
    FOUR,
    Core,
    multiply,
    endpoints,
    panel,
    joint,
    all_moments,
    record,
    moment,
    adds,
    display,
    signed_bounds,
)


class Dual:
    def __init__(self, a, b):
        self.a, self.b = a, b

    def __mul__(self, k):
        if not isinstance(k, Dual):
            return Dual(k * self.a, k * self.b)
        return Dual(self.a * k.a, self.a * k.b + self.b * k.a)

    __rmul__ = __mul__

    def __add__(self, k):
        if not isinstance(k, Dual):
            return Dual(self.a + k, self.b)
        return Dual(self.a + k.a, self.b + k.b)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def shift(self, x):
        if not x:
            return self
        return Dual(0, self.a if x == 1 else 0)


def layer(c, P, labels):
    ctx = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX])
    z = ctx.gens()
    w = [-int(i in (6, 7, 9, 10, 13, 14)) for i in IDX]

    @cache
    def weight(K):
        return sum(w[i] for i in K)

    @cache
    def mon(K):
        return prod(z[i] for i in K)

    S, W, tree, test = P
    u = min(weight(k) for k in c.det)
    uc, uc1 = [sum(mon(k) for k in c.det if weight(k) == u + t) for t in (0, 1)]
    h = {p: min(weight(D) for D, v in L) for p, L in W.items()}

    @cache
    def wick(p):
        return Dual(
            *(
                sum(
                    (mon(D) * v for D, v in W[p] if weight(D) == h[p] + a),
                    ctx.constant(0),
                )
                for a in (0, 1)
            )
        )

    @cache
    def met(K):
        if not K:
            return 0, []
        tab = []
        for i in range(1, len(K)):
            p, k = (K[0], K[i]), K[1:i] + K[i + 1 :]
            tab.append((h[p] + met(k)[0], p, k))
        v = min(t for t, p, k in tab)
        return v, [(t - v, p, k) for t, p, k in tab if t <= v + 1]

    @cache
    def haf(K):
        if not K:
            return Dual(1, 0)
        return sum((wick(p) * haf(k)).shift(x) for x, p, k in met(K)[1])

    pos = {
        m: {j: min(weight(K) for K, v in E) for j, E in L.items()}
        for m, L in tree.items()
    }

    @cache
    def current(m, e):
        ans = []
        for t in (0, 1):
            B = [ctx.constant(0)] * 3
            for K, v in tree[m][e]:
                if weight(K) == pos[m][e] + t:
                    B = [x + mon(K) * y for x, y in zip(B, v)]
            ans.append(B)
        return [Dual(*k) for k in zip(*ans)]

    @cache
    def block(m, I, tab):
        V = multiply(current(m, i) for i in I)
        return [sum(V[j] * v for j, v in row) for row in tab]

    out = {}
    for key, (a, b, den, tab, signs, sigma) in test.items():
        if key not in labels:
            continue
        coeff = Dual(ctx.constant(0), ctx.constant(0))
        x, y = pos[a], pos[b]
        cx = {I: sum(x[i] for i in I) for I in FOUR if all(j in x for j in I)}
        cy = {I: sum(y[i] for i in I) for I in FOUR if all(j in y for j in I)}
        C = Counter()
        for I, J, K, d in signs:
            if I not in cx or J not in cy:
                continue
            v = met(K)[0] + cx[I] + cy[J] - 6 * u + weight(a + b) - w[14]
            assert v >= -24
            if v > -23:
                continue
            A = block(a, I, tuple(p for p, q in tab))
            B = block(b, J, tuple(q for p, q in tab))
            C[v] += 1
            term = sum(r * s for r, s in zip(A, B)).shift(v + 24)
            coeff += term * haf(K) * d
        mult = mon(a + b) * (-sigma)

        def divide(X):
            Y, check = divmod(X, z[14] * uc**6)
            assert not check
            return Y

        first = divide(coeff.a * mult)
        second = divide(coeff.b * mult - 6 * first * z[14] * uc**5 * uc1)

        def decode(p):
            return {
                tuple(map(int, K)): Fraction(int(v), 8 * den)
                for K, v in p.to_dict().items()
            }

        out[key] = decode(first), decode(second), C
    return out


def run():
    c = Core(endpoints(176))
    L = [v for v in LABELS if GRAPHS[v[0]]["core"] == 28]
    P = panel(c, L)
    check = joint(c, P)
    rows = layer(c, P, check)
    T = (6, 7, 14)
    W = (9, 10, 13)
    data = []
    allpowers = set()
    for key, (p0, p1, count) in rows.items():
        assert check[key] == p0
        assert all(sum(v[j] for j in T + W) == 23 and sum(v) == 30 for v in p1)
        allpowers.update(p1)
        data.append([key[0], key[1], count[-24], count[-23], len(p0), len(p1)])
    summary = Counter(sum(v[i] for i in T) + 3 for v in allpowers)
    assert set(summary) == set(range(13, 17))
    outcome = {}
    old = json.loads(Path(__file__).with_name("extreme.json").read_text())
    total = {j: tuple(map(Fraction, old["complete"][str(j)])) for j in [2, 4]}
    before = total.copy()
    all_moments.clear()
    for X in [T, W]:
        part = {
            k: {p: t for p, t in p1.items() if sum(p[i] for i in X) == 12}
            for k, (p0, p1, count) in rows.items()
        }
        item, value = record(part, L, X == W)
        outcome[str(X)] = item
        for j, t in value.items():
            total[j] = adds(total[j], t)
    ref = {tuple(k): tuple(map(Fraction, v)) for k, v in old["moments"]}
    assert all(moment(*key) == ref[key] for key in all_moments)
    new = {j: adds(total[j], before[j], -1) for j in total}
    return dict(
        counts=data,
        by_S5=summary,
        parts=outcome,
        moments=len(all_moments),
        increment=display(new),
        floor45={j: signed_bounds(v) for j, v in new.items()},
        with_extreme=display(total),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
