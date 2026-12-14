from itertools import permutations
from pathlib import Path
from math import comb, factorial
from functools import lru_cache
from flint import fmpq as Q, fmpq_mpoly_ctx
import json, signed5


def physical(path, folder):
    vals = signed5.read(path, folder)
    D = {}
    for i, P in enumerate(signed5.pens[1:2] + signed5.pens[5:] + signed5.pens[:1] * 3):
        for z, c in P.to_dict().items():
            a = [
                (0, 0, 0),
                (1, 0, 0),
                (0, 1, 0),
                (0, 0, 1),
                (0, 1, 1),
                (1, 0, 1),
                (1, 1, 0),
            ][i] + tuple(map(int, z))
            D[a] = int(c)
    N = {}
    for k, row in zip(signed5.p5.GRID, vals, strict=True):
        for i, p in enumerate(row):
            for j, c in enumerate(p.coeffs()):
                if c:
                    N[tuple(k) + (i, j)] = c
    return N, D


def multivar(N, D, r):
    ring = fmpq_mpoly_ctx.get(["t0", "t1", "t2", "x", "y"])
    P = ring.from_dict({a: c * r ** (sum(a) + 5) for a, c in N.items()})
    U = ring.from_dict({a: c * r ** sum(a) for a, c in D.items()})
    return P, U


def subset_ranks(U):
    support = [tuple(map(int, a)) for a in U.to_dict()]
    return [
        max(sum(k for i, k in enumerate(a) if s >> i & 1) for a in support)
        for s in range(32)
    ]


def moment(P, ranks, j):
    b = 15 + 2 * j

    # Evaluate each side of the dummy length by its own nested subsets.
    @lru_cache(maxsize=None)
    def weight(mask, exps):
        if not mask:
            return Q(1), Q(1)
        t = mask
        inside = Q(1)
        outside = Q(0)
        for i, k in enumerate(exps):
            inside *= k
            bit = t & -t
            t -= bit
            u, v = weight(mask - bit, exps[:i] + exps[i + 1 :])
            outside += v
        gap = b * ranks[mask] - 2 * sum(exps)
        assert gap > 0
        return 1 / inside, 2 * outside / gap

    total = Q(0)
    norm = Q(0)
    ids = [tuple(i for i in range(5) if s >> i & 1) for s in range(32)]
    for a, c in P.to_dict().items():
        e = tuple(int(k) + 1 for k in a)
        t = []
        for i, s in enumerate(ids):
            t.append(weight(i, tuple(e[u] for u in s)))
        m = sum(t[i][0] * t[31 - i][1] for i in range(32))
        total += m * c
        if j == 0:
            norm += m * abs(c)
    weight.cache_clear()
    return total, norm


def bounds(D, r):
    from collections import Counter

    # Projectivize with t5 the exterior scale.
    support = {a + (5 - sum(a),): c * r ** sum(a) for a, c in D.items()}
    hist = Counter()
    for p in permutations(range(6)):
        deg = [sum(i * a[k] for i, k in enumerate(p)) for a in support]
        hist[max(deg) - min(deg)] += 1
        tails = [tuple(sum(a[k] for k in p[i:]) for i in range(1, 6)) for a in support]
        assert tuple(map(min, zip(*tails))) in tails
    return dict(
        tau=sum(support.values()),
        minimum=min(support.values()),
        sector_degrees=dict(sorted(hist.items())),
        order=sum(v * (k + 2) ** 5 for k, v in hist.items()),
    )


def single(N, D):
    import sympy as S

    U0, U1 = (sum(v for a, v in D.items() if a[0] == i) for i in range(2))
    p = [sum(Q(v) for a, v in N.items() if a[0] == i) for i in range(7)]
    q = S.Rational(15, 2)
    n = S.symbols("n")
    ls = [(S.Integer(i + 1), q - 1 - i) for i in range(7)]
    c = [S.Rational(U1, U0 + U1), S.Rational(U0, U0 + U1)]
    rates = []
    for j, base in enumerate([1, S.Rational(1, 2)]):
        # Divide by the hypergeometric term with lambda = base.
        v = S.cancel(
            sum(
                S.Rational(str(w))
                / lam[j]
                * S.rf(base + 1, int(lam[j] - base))
                / S.rf(n + base + 1, int(lam[j] - base))
                for w, lam in zip(p, ls)
            )
        )
        rates.append(S.cancel(c[j] * (n + q) / (n + base + 1) * v.subs(n, n + 1) / v))
    a, b = rates
    A, B = [S.cancel(v * v.subs(n, n + 1)) for v in rates]
    polys = [S.cancel(a * B - b * A), S.cancel(A - B), S.cancel(b - a)]
    scale = S.lcm([v.as_numer_denom()[1] for v in polys])
    rows = [S.Poly(S.cancel(v * scale), n, domain=S.ZZ) for v in polys]
    g = rows[0].gcd(rows[1]).gcd(rows[2])
    rows = [z.exquo(g) for z in rows]
    assert not any(
        k >= 0 for k in S.polys.polytools.ground_roots(rows[-1]) if k.is_Integer
    )
    seq = []
    for k in range(65):
        u = sum(
            S.Rational(str(w)) / lam[j] * S.rf(q, k) * c[j] ** k / S.rf(1 + lam[j], k)
            for w, lam in zip(p, ls)
            for j in range(2)
        )
        seq.append(u)
        if k >= 2:
            assert sum(row.eval(k - 2) * v for row, v in zip(rows, seq[-3:])) == 0
    # Exact integral including sqrt(U0) but excluding pi.
    beta = sum(
        S.Rational(str(w))
        * S.factorial(i)
        / S.rf(q - 1 - i, i + 1)
        * S.Rational(U0) ** (i - 6)
        / U1 ** (i + 1)
        for i, w in enumerate(p)
    )
    return dict(
        linear=[U0, U1],
        numerator=list(map(str, p)),
        coefficients_ascending=[
            list(map(int, reversed(row.all_coeffs()))) for row in rows
        ],
        seeds=list(map(str, seq[:2])),
        max_degree=max(int(row.degree()) for row in rows),
        checked_terms=len(seq),
        times_sqrt_U0=str(beta),
    )


def main(path, folder):
    N, D = physical(path, folder)
    assert len(N) == 2616 and all(z < 0 for z in N.values())
    r = 7
    data = bounds(D, r)
    P, U = multivar(N, D, r)
    assert U(1, 1, 1, 1, 1) == data["tau"]
    ranks = subset_ranks(U)
    count = []
    raw = []
    series = []
    q = Q(15, 2)
    f = Q(1)
    for n in range(7):
        count.append(len(P))
        u, v = moment(P, ranks, n)
        if not n:
            assert v == -u
        raw.append(u)
        series.append(
            f
            * sum(
                Q((-1) ** j * comb(n, j), data["tau"] ** j) * v
                for j, v in enumerate(raw)
            )
        )
        P *= U
        f *= (n + q) / (n + 1)
    assert all(z < 0 for z in series)
    return dict(
        orders=[factorial(15) * 56**14, factorial(12) * 37**11],
        five=dict(
            **data,
            powers=count,
            ranks=ranks,
            raw=list(map(str, raw)),
            series=list(map(str, series))
        ),
        one=single(N, D),
    )


if __name__ == "__main__":
    from argparse import ArgumentParser
    from tempfile import TemporaryDirectory

    p = ArgumentParser()
    p.add_argument("path")
    p.add_argument("--cache", type=Path)
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(exist_ok=True, parents=True)
        print(json.dumps(main(args.path, folder), indent=2))
