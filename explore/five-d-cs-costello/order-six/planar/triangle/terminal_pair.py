"""Seven exact integrations on the one-corner terminal disk."""

import json
from collections import defaultdict
from math import comb

from flint import arb, ctx, fmpq_mpoly_ctx
from terminal_edge import Q, beta_rule, Pol, T, beta, witness

C = fmpq_mpoly_ctx.get(("h", "w", "u", "v", "z", "s", "y"))
h, w, u, v, z, s, y = C.gens()


def mul(k, P):
    return tuple(k * p for p in P)


def add(*P):
    return tuple(map(sum, zip(*P)))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def pol(a, b, t, x):
    d = 1 - b
    r = a * d / (b * (1 - a))
    be = x * t
    al = (1 - x) * r * t
    L0 = (1 - x) / (1 - be)
    l = (h - b / L0) / d
    e = l * w
    D = 1 - w * h
    P = 1 - e * d
    A = l * x * u + (1 - l) * z
    B = l * (1 - x) * v + (1 - l) * (1 - z)
    C0 = x * (1 - u) + (1 - x) * (1 - v)
    Vc = 1 - be * u - (1 - be) * v
    Vb = (1 - be) * v
    J0 = A * Vc - l * C0 * be * u
    T0 = (1 - t) / ((1 - x) * t)
    Cstar = (
        (1 - e) * u * l * C0 * Vb
        + b * B * A * (L0 - w) * Vc / (d * L0 * be)
        + b * T0 * (1 - u) * A * ((L0 - w * b) * B / (d * L0) - e * Vb)
    )
    R = D * A * C0 - w * (1 - e) * d * J0
    W = 1 - s + s * B
    F = (1 - s * y * P) * Cstar + b * y / (d * L0 * be) * (
        (W + s * B) * R + s * D * A * C0 * (B + y * P * W)
    )
    F = F * l * (1 - l) * J0

    diff = (A - be * u, B - Vb)
    Yn = add(mul(D, (A, B)), mul(e * d, diff))
    Jn = add(mul(D, (0, v)), mul(-b * w / (1 - x), diff))
    In = mul(D, (u, 0))
    Un = add(mul(1 - al, In), mul(al, Jn))
    Vn = add(mul(be, In), mul(1 - be, Jn))
    Z = (s * A, W)
    Qn = add(Yn, mul(y * D, Z))
    coords = [
        (1, 0),
        (0, 1),
        (0, 0),
        Z,
        Qn,
        add(mul(a, Qn), mul(1 - a, Un)),
        add(mul(b, Qn), mul(1 - b, Vn)),
    ]
    den = [1, 1, 1, 1, (1 + y) * D, (1 + a * y) * D, (1 + b * y) * D]
    g = D * (1 + y) * (1 + a * y) * (1 + b * y)
    sq = C.constant(0)
    for i, j, k in T:
        num = (
            det(coords[i], coords[j]) * den[k]
            + det(coords[j], coords[k]) * den[i]
            + det(coords[k], coords[i]) * den[j]
        )
        A0 = (num * g) // (den[i] * den[j] * den[k])
        assert A0 * den[i] * den[j] * den[k] == num * g
        sq += A0 * A0

    return F, sq


def moment(j, k, n, H, W, D):
    assert D**2 == 1 - H * W

    def rows(m):
        for i in range(m + 1):
            p = 2 * i - 2 * n + 1
            yield p, Q((-1) ** i * comb(m, i) * 2, p)

    def A(m):
        return sum(c * (1 - D**p) for p, c in rows(m))

    if j != k:
        return (H ** (j - k) * A(k) - W ** (k - j) * A(j)) / (j - k), Q(0)
    const = log = Q(0)
    for p, c in rows(j):
        p0 = (p - 1) // 2
        u = D - 1
        for i in range(min(0, p0), max(0, p0)):
            d = 2 * i + 3
            u += (1 if p > 0 else -1) * (D**d - 1) / d
        const -= 2 * c * u
        log += 2 * c
    return const, log


def reduce(B, k, a, b, t, x):
    d = 1 - b
    r = a * d / (b * (1 - a))
    H0 = b * (1 - x * t) / (1 - x)
    H1 = H0 + d
    tau = 1 - t * (r * (1 - x) + x)
    W = (1 - x) * (1 - r * t) / tau
    fact = (1 - a) * d * d * t / (2 * b * (1 - x * t))
    U = defaultdict(Q)
    beta = [
        beta_rule(Pol([0, 1]) ** i, [Q(1), a, b], 3 + 2 * k) for i in range(3 + 6 * k)
    ]
    for (i, j, A, C, D, p, q), c in B.terms():
        U[int(i), int(j)] += (
            c * 2 * beta[int(q)] / int((1 + A) * (1 + C) * (1 + D) * (5 + 2 * p))
        )

    const = log = Q(0)
    for (j, m), c in U.items():
        a0, b0 = moment(j, m, 4 + 2 * k, H0, W, Q(9, 16))
        a1, b1 = moment(j, m, 4 + 2 * k, H1, W, Q(5, 16))
        assert b0 == b1
        const += (a1 - a0) * c
        log += b0 * c
    coeff = [const * fact, log * fact]
    check = arb(0)
    for (j, m), c in U.items():
        if c:
            check += arb(c) * (
                series(j, m, 4 + 2 * k, H1, W) - series(j, m, 4 + 2 * k, H0, W)
            )
    exact = arb(coeff[0]) + arb(coeff[1]) * arb(Q(21, 25)).log()
    check *= arb(fact)
    assert exact.overlaps(check) and check.rad() < arb(10) ** -55 and check > 0
    return dict(
        terms=len(B),
        degrees=[int(i) for i in B.degrees()],
        moments=sum(c != 0 for c in U.values()),
        signed=[str(z) for z in coeff],
        floor50=int((exact * 10**50).floor().unique_fmpz()),
    )


def series(j, k, n, H, W):
    N = 2048
    z = arb(H * W)
    p = arb(1)
    out = arb(0)
    for i in range(N):
        out += p / ((j + i + 1) * (k + i + 1))
        p *= z * (2 * n + 1 + 2 * i) / (2 * i + 2)
    ratio = z * (2 * n + 1 + 2 * N) / (2 * N + 2)
    assert ratio < 1
    return (out + arb(0, p / (1 - ratio))) * arb(H ** (j + 1) * W ** (k + 1))


def samples(P, A, a, b, t, x):
    count = 0
    be = x * t
    d = 1 - b
    r = a * d / b / (1 - a)
    tau = 1 - t * (r * (1 - x) + x)
    Wm = (1 - x) * (1 - r * t) / tau
    for j in range(31):
        l, w, u0, v0, z0, s0, h0 = [
            Q(1 + (7 * j * j + 5 * i * j + 13 * i) % 37, 39) for i in range(7)
        ]
        w *= Wm
        H = b * (1 - be) / (1 - x) + d * l
        y0 = h0 / (1 - h0)
        args = [
            h0,
            s0,
            l,
            u0,
            v0,
            z0,
            l * w,
            x,
            t,
            a * (1 + y0) / (1 + a * y0),
            b * (1 + y0) / (1 + b * y0),
        ]
        _, _, pos = beta(*args)
        N0, _, F0, *_ = witness(*args)
        tup = (H, w, u0, v0, z0, s0, y0)
        D = 1 - w * H
        assert P(*tup) == l * N0 * F0 * 2 * b * (1 - be) * D**4 / ((1 - a) * d**3 * t)
        coords = [(1, 0), (0, 1), (0, 0)] + pos.tolist()

        def area(f):
            i, j, k = [coords[n] for n in f]
            return det(i, j) + det(j, k) + det(k, i)

        assert (
            A(*tup)
            == sum(area(f) ** 2 for f in T)
            * (D * (1 + y0) * (1 + a * y0) * (1 + b * y0)) ** 2
        )
        count += 1
    return count


def curves():
    """Check the endpoint changes and normalized simple-pole derivative."""
    from sympy import symbols, cancel, diff

    r, b, j, t, x, p = symbols("r b j t x p")
    u = 1 - b + r * b
    tau = 1 - r * t + x * t * (r - 1)
    wm = (1 - x) * (1 - r * t) / tau
    H = b * (1 - x * t) / (1 - x)
    J = r * x * t * (1 - t) / tau
    assert not cancel(1 - wm * H - (1 - b + b * J))
    assert not cancel(1 - wm * (H + 1 - b) - x * (1 - t) * (1 - b + b * r * t) / tau)
    T0 = 1 - j + j / r
    xs = j * (1 - r * t) / (r * t * (T0 - t))
    assert not cancel(J.subs(x, xs) - j)
    assert not cancel((1 - x).subs(x, xs) - (1 - t) * (r * t - j) / (r * t * (T0 - t)))
    assert not cancel(tau.subs(x, xs) - (1 - t) * (1 - r * t) / (T0 - t))
    assert not cancel(
        (x * (1 - x) * tau).subs(x, xs)
        - j * ((1 - t) * (1 - r * t) / (r * t * (T0 - t))) ** 2 * (r * t - j) / (T0 - t)
    )
    P = -(1 - x) / (x * (1 - t))
    assert not cancel((H + 1 - b).subs(b, P))
    assert not cancel(u.subs(b, P) - (1 - x * t - r * (1 - x)) / (x * (1 - t)))
    assert not cancel((1 - b + b * r * t).subs(b, P) - tau / (x * (1 - t)))
    for k in range(4):
        Qb = b**k
        Qp = p**k
        R = (Qp - Qb + (b - p) * (diff(Qb, b) + diff(Qp, p)) / 2) / (b - p) ** 2
        assert not cancel(R - ((b - p) / 2 if k == 3 else 0))
    return True


if __name__ == "__main__":
    ctx.prec = 384
    data = Q(1, 4), Q(25, 36), Q(3, 8), Q(3, 8)
    F, A = pol(*data)
    print(
        json.dumps(
            dict(
                curves=curves(),
                samples=samples(F, A, *data),
                bare=reduce(F, 0, *data),
                S2=reduce(F * A, 1, *data),
            ),
            indent=2,
        )
    )
