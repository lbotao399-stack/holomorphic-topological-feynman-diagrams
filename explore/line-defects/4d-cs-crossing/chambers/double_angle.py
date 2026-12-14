"""Two-angle mixed Taylor terms. Full-plane contractions and restricted alphabets."""

from itertools import combinations
import json
import sympy as sp
from path_jets import x, y, z, s, v, t, G, Q, W, X, Y, T, S, Z, a, b, check

u, w, U, V, L, h = sp.symbols("u w U V L h")
tau = L**2 - 1
d = u + w
Delta = U + V
D = (1 - u * w) * tau - (U - u) * (V - w)
N = (U - u) * (U + w) + (1 - u * w) * tau


def plane():
    ca = (Z - X - Y) / 2
    cb = (Z - S - T) / 2
    A = sp.Matrix([[X, ca], [ca, Y]])
    B = sp.Matrix([[T, cb], [cb, S]])
    F = sp.Matrix(
        [
            [-s * v - s * y - v * y - v * z, -t * y + v * z],
            [-s * x + v * z, -t * v - t * x - v * x - v * z],
        ]
    )
    AF = -sp.Matrix([[s + v, t], [s, t + v]]) / W
    BF = -sp.Matrix([[y + v, x], [y, x + v]]) / Q
    rho = v**2 / (W * Q)
    delta = sp.Matrix([[-1, 1]])
    check(
        *(A * AF - F),
        *(B * BF - F.T),
        *(delta * AF + v / W * delta),
        *(delta * AF * BF - rho * delta),
        (AF * BF).trace() - 1 - rho,
        (AF * BF).det() - rho
    )
    check(A.det() - G * W, B.det() - G * Q, (delta * B.adjugate() * delta.T)[0] - Z)
    c, r = sp.symbols("c rho")
    check(1 - (1 - c * c) * r / (1 - c * c * r) - (1 - r) / (1 - c * c * r))
    for n in range(13):
        check(
            sp.rf(sp.Rational(3, 2), n) / sp.factorial(n)
            - (2 * n + 1) * sp.binomial(2 * n, n) / 4**n
        )
    return {"transfer_matrices": 2, "binomial_orders": 13}


def measure():
    change = {
        x: (U - u) / Delta,
        y: (V - w) / Delta,
        v: d / Delta,
        t: d * (u * L**2 - U) / Delta**2,
        s: d * (w * L**2 - V) / Delta**2,
        z: D / Delta**2,
    }
    GG = d**2 * tau**2 / Delta**4
    ZZ = d**2 * tau / Delta**2
    WW = d**2 * L**2 / Delta**2
    check(
        Q.xreplace(change) - 1,
        W.xreplace(change) - WW,
        Z.xreplace(change) - ZZ,
        G.xreplace(change) - GG,
        a.xreplace(change) - ZZ * U / Delta,
        b.xreplace(change) - ZZ * u / d,
    )
    vol = 2 * tau**2 * d**3 / Delta**9 * 2 * L
    bare = change[z] ** 2 * (GG - change[z] * ZZ) * ZZ / (GG**4 * (d * L / Delta))
    check(vol * bare - 4 * D**2 * (tau - D) / (tau**4 * d**2 * Delta**2))
    check((w * L**2 - w - (1 - u * w) * tau / (U - u)) * (U - u) - tau * (w * U - 1))
    return {"angle_one": "L/U, L/V", "angle_two": "1/u, 1/w"}


def split(max_degree=9):
    plus = (U + w) ** 2 + (1 + w * w) * tau
    minus = (U - u) ** 2 + (1 + u * u) * tau
    check(N - (plus - (U + w * L**2) * d), N - (minus + (U - u * L**2) * d))
    check(
        N.subs(u, U / L**2) - tau * (U * U + L**2) / L**2,
        N.subs(u, 1 / w) - (U + w) * (U * w - 1) / w,
        N.subs(w, 1 / U) - (U - u) * (U * U + L**2) / U,
        N.subs(w, 1 / u) - (U - u) * (1 + U * u) / u,
    )
    # Formal residues at h=0 and h=-A/p sum to the h^-1 coefficient at infinity.
    A, p = sp.symbols("A p")
    n = 0
    for j in range(-max_degree, max_degree + 1):
        for k in range(1, max_degree + 1):
            atzero = sp.S.Zero
            if j < 0:
                atzero = sp.binomial(-k, -1 - j) * p ** (-1 - j) / A ** (k - 1 - j)
            atroot = sp.binomial(j, k - 1) * (-A / p) ** (j + 1 - k) / p**k
            atinf = sp.S.Zero
            if j + 1 >= k:
                atinf = sp.binomial(-k, j + 1 - k) * A ** (j + 1 - k) / p ** (j + 1)
            check(atzero + atroot - atinf)
            n += 1
    # Rational logarithmic derivative of the dilogarithm argument.
    arg = -A / (p * h)
    check(arg.diff(h) / arg + 1 / h, 1 - arg - (A + p * h) / (p * h))
    return {"residue_pairs": n}


def factors(expressions):
    return {
        str(f)
        for expr in expressions
        for part in sp.together(expr).as_numer_denom()
        for f, _ in sp.factor_list(part, extension=sp.I)[1]
    }


def pairs(letters):
    return [x - y for x, y in combinations(letters, 2)]


def crossed():
    Qp = (U + w) ** 2 + tau * (1 + w * w)
    p = U + w * L**2
    n = Qp - p * h
    h1 = p / L**2
    h2 = (1 + w**2) / w
    D1 = n.diff(U) - h / p * n.diff(h)
    D2 = n.diff(U) + (Qp.diff(U) - h) / p * n.diff(h)
    check(D1 - Qp.diff(U), D2)
    # R(a)=1 at both roots of Qp, R(e)=1 at the coalescing endpoint.
    rtop = n.subs(h, h2) * h1
    rbot = n.subs(h, h1) * h2
    check(rtop - rbot - Qp * (h1 - h2), (h1 - h2).subs(U, L**2 / w))
    check(Qp.subs(U, 1 / w) - (1 + w**2) * (1 + w**2 * L**2) / w**2)
    # Guard against using an unrestricted collision bound.
    bad = sp.factor(Qp.subs(U, L**2 / w) * w**2)
    assert sp.degree(bad, w) == 4
    return {
        "deleted_pair": "upper endpoint and quadratic roots",
        "excluded_quartic": str(bad),
        "lowering_fields": 2,
    }


def letters():
    I = sp.I
    # Norms against the quadratic root pair compute its two differences at once.
    rows = []
    for q, sign, endpoints in [
        (u, 1, [u, u * L**2, -1 / u]),
        (w, -1, [-w, -w * L**2, 1 / w, L**2 / w]),
    ]:
        discr = tau * (1 + q**2)
        allowed = [q, L, L - 1, L + 1, 1 + q * q, 1 + L * L * q * q, L * L + q * q]
        values = endpoints + [I * L, -I * L]
        fac = factors(
            [discr]
            + pairs(values + [0])
            + [
                (value - sign * q) ** 2 + discr
                for value in values
                if not (q == w and value == L**2 / w)
            ]
        )
        assert fac <= factors(allowed), fac - factors(allowed)
        rows.append(sorted(fac))
    A, B = sp.symbols("a b")
    q = 2 * B / (1 - B**2)
    ell = (1 + A**2) / (1 - A**2)
    check(
        ell**2 - 1 - (2 * A / (1 - A**2)) ** 2,
        1 + q * q - ((1 + B * B) / (1 - B**2)) ** 2,
    )
    bletters = [0, 1, -1, I, -I] + [
        s * I * (1 + e * A) / (1 - e * A) for e in [1, -1, I, -I] for s in [1, -1]
    ]
    qfac = [q, 1 + q * q, 1 + q * q * ell**2, ell**2 + q * q, 1 - B * B]
    moving = set()
    for expr in qfac:
        for part in sp.together(expr).as_numer_denom():
            for f, _ in sp.factor_list(part, extension=I)[1]:
                if f.has(B):
                    assert f.as_poly(B).degree() == 1
                    root = sp.cancel(-f.subs(B, 0) / f.diff(B))
                    assert any(sp.cancel(root - pt) == 0 for pt in bletters)
                    moving.add(root)
    assert len(moving) == 13
    final = {
        f.monic()
        for expr in pairs(bletters)
        for part in sp.together(expr).as_numer_denom()
        for f, _ in sp.Poly(part, A, extension=I).factor_list()[1]
    }
    test = sp.Poly(A * (A**8 - 1), A, extension=I)
    assert all(test.rem(f).is_zero for f in final)
    return {
        "q_factors": rows,
        "b_letters": len(moving),
        "terminal_factors": sorted(str(f.as_expr()) for f in final),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "plane": plane(),
                "crossed": crossed(),
                "measure": measure(),
                "split": split(),
                "letters": letters(),
            },
            indent=2,
            sort_keys=True,
        )
    )
