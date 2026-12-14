"""Finite polynomial identities for the nonzero-level degree-three tail."""

from functools import cache
import json
from flint import fmpz_mat, fmpz_poly, nmod_mat
import sympy as sp

w, z, q, b, t = sp.symbols("w z q b t")


def generators():
    # Sum and product of X after h_1=t and h_2=0, and sum of Y.
    x = t + z - b * w
    y = z + w
    p = (x * x + b * (y * y - 2 * q) - (1 + b) * z * z) / 2
    X, Y = [2, x], [2, y]
    for j in range(2, 6):
        X.append(sp.expand(x * X[-1] - p * X[-2]))
        Y.append(sp.expand(y * Y[-1] - q * Y[-2]))
    h = [sp.expand(X[j] + b * Y[j] - (1 + b) * z**j) for j in range(1, 6)]
    assert h[:2] == [t, 0]
    M = (z * z - z * x + p) * (z * z - z * y + q)
    return [(h[j - 1], j) for j in range(3, 6)] + [(M, 4)]


@cache
def words(n):
    return [
        (i, j, k, n - 2 * i - j - k)
        for i in range(n // 2 + 1)
        for j in range(n - 2 * i + 1)
        for k in range(n - 2 * i - j + 1)
    ]


def rows(n, section=False):
    def basis(m):
        return [v for v in words(m) if not section or v[2] == 0]

    loc = {v: i for i, v in enumerate(basis(n))}
    out = []
    for f, m in generators():
        if section:
            f = f.subs(z, -w)
        terms = {}
        for powers, coeff in sp.Poly(4 * f, q, w, z, t).terms():
            terms[powers] = fmpz_poly(
                [int(d) for d in sp.Poly(coeff, b, domain=sp.ZZ).all_coeffs()[::-1]]
            )
        for v in basis(n - m):
            out.append(
                {loc[tuple(i + j for i, j in zip(v, u))]: c for u, c in terms.items()}
            )
    # The last row tests t^n. The last exponent counts powers of t.
    assert words(n)[0] == (0, 0, 0, n)
    return out + [{0: fmpz_poly([1])}]


def evaluate(F, v, d):
    A = fmpz_mat(len(F), d)
    for i, row in enumerate(F):
        for j, c in row.items():
            A[i, j] = c(v)
    return A


def pivots(A):
    R, _, rank = A.rref()
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(rank)]


def interpolate(values):
    # Values at consecutive integers. Integral result guaranteed for determinants.
    p = fmpz_poly()
    base = fmpz_poly([1])
    for i, v in enumerate(values):
        c, r = divmod(v - p(i), base(i))
        assert not r
        p += base * c
        base *= fmpz_poly([-i, 1])
    return p


def uniform():
    F = rows(9)
    d = len(words(9))
    I = pivots(evaluate(F[:-1], 3, d).transpose())
    J = pivots(evaluate([F[i] for i in I], 3, d))
    r = len(I)
    assert (len(F) - 1, d, r, len(J)) == (140, 125, 113, 113)
    # deg A_ij bounded by the sum of the row and column weights.
    cols = [i + j for i, j, k, l in words(9)]
    shift = [max(p.degree() - cols[j] for j, p in row.items()) for row in F]
    upper = sum(sorted(shift)[-r - 1 :]) + sum(sorted(cols)[-r - 1 :])
    assert upper == 231
    for v in range(upper + 1):
        assert evaluate(F, v, d).rank() <= r
    # The square minor from the unaugmented rows.
    idx = {j: a for a, j in enumerate(J)}
    sub = [{idx[j]: c for j, c in F[i].items() if j in idx} for i in I]
    lower = sum(shift[i] for i in I) + sum(cols[j] for j in J)
    assert lower == 178
    det = interpolate(evaluate(sub, v, r).det() for v in range(lower + 1))
    B = fmpz_poly([0, 1])
    extra = 15 * B**2 + 41 * B + 15
    factor = (
        B**65 * (B - 1) ** 10 * (B + 1) ** 36 * (B + 2) ** 4 * (2 * B + 1) ** 4 * extra
    )
    assert det * factor[factor.degree()] == factor * det[det.degree()]
    assert det.degree() == factor.degree()
    assert extra(2) == 157 and sp.isprime(157)
    assert sp.Poly(15 * b**2 + 41 * b + 15, b).is_irreducible
    assert nmod_mat(evaluate(F[:-1], 2, d).tolist(), 157).rank() == r
    return dict(
        matrix=[len(F) - 1, d],
        rank=r,
        augmented_minor_degree_bound=upper,
        witness_degree_bound=lower,
        witness_factor=str(factor.factor()[1]),
        witness_leading=str(det[det.degree()]),
        extra_root_test=[2, 157, r],
    )


def section_test():
    # Degree ten in the quotient by z+w, using two independently chosen minors.
    F = rows(10, section=True)[:-1]
    d = sum(v[2] == 0 for v in words(10))
    g = fmpz_poly()
    bounds = []
    for G in [F, F[::-1]]:
        I = pivots(evaluate(G, 3, d).transpose())
        assert len(I) == d == 36
        sub = [G[i] for i in I]
        deg = sum(max(c.degree() for c in r.values()) for r in sub)
        p = interpolate(evaluate(sub, v, d).det() for v in range(deg + 1))
        g = g.gcd(p)
        bounds.append(deg)
    B = fmpz_poly([0, 1])
    assert g == g[g.degree()] * B**11 * (B - 1) * (B + 1) ** 2
    return dict(
        matrix=[len(F), d], degree_bounds=bounds, common_factor=str(g.factor()[1])
    )


def exact(n, v):
    F = rows(n)
    d = len(words(n))
    return [evaluate(data, v, d).rank() for data in (F[:-1], F)]


if __name__ == "__main__":
    out = uniform()
    out["linear_section"] = section_test()
    assert exact(9, -2) == [111, 111]
    out["resonance_nine"] = [111, 111]
    tests = [(3, 8), (-2, 7), (-2, 8), (2, 7), (2, 8)]
    out["rank_tests"] = []
    for v, n in tests:
        ranks = exact(n, v)
        assert ranks[1] - ranks[0] == int((v, n) not in [(-2, 8), (2, 8)])
        out["rank_tests"].append(dict(b=v, power=n, ranks=ranks))
    print(json.dumps(out, indent=2))
