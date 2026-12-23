"""Highest mixed pole blocks at weight 55, degree 23, count three.

Use the Rees embedding with the common parameter suppressed. Every F power
fixes the Hessian derivative degree in the source and in each target.
"""

from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx, fmpq as Q, nmod_mat


letters = [(i, n - i) for n in range(3, 9) for i in range(n + 1)]
ring = fmpq_mpoly_ctx.get(["F"] + [f"g_{i}_{j}" for i, j in letters])
F, *allk = ring.gens()
K = defaultdict(lambda: F * 0, zip(letters, allk))
a, b, c, d = [K[i, 3 - i] for i in reversed(range(4))]
one = F**0
zero = F * 0
A = 6 * b * d - 2 * c**2
B = b * c - 9 * a * d
C = 6 * a * c - 2 * b**2
I = c**2 - 3 * b * d
J = 2 * c**3 - 9 * b * c * d + 27 * a * d**2
Delta = (B**2 - A * C) / 3


def deriv(p, func, v=zero):
    z = v * p.derivative(0) if v else zero
    for l, x in enumerate(letters, 1):
        d = p.derivative(l)
        if d:
            z += d * func(*x)
    return z


def S(p):
    return deriv(p, lambda i, j: -(j + 1) * K[i - 1, j + 1] if i else zero)


def R(p):
    return deriv(p, lambda i, j: -(i + 1) * K[i + 1, j - 1] if j else zero)


def U(p):
    return deriv(p, lambda i, j: -(2 - i + 2 * j) * K[i - 1, j], 3 * B)


def T(p, l):
    return deriv(p, lambda i, j: -(j + 1) * K[i - l, j + 1], A if l == 2 else zero)


def coef(x, i, j, e, f):
    if x == "V":
        return -Q(e, f + 1) * (i * (f + 1) - j * (e - 1))
    if x[0] == "W":
        return f
    k = x[1]
    return Q(k, 2) + (Q(1, f + 1) + Q(3 * e, (k + 1) * (f + 1)) - 3) * (
        i * (f + 1) - j * (e + k)
    )


@cache
def anchor(x, u, v):
    m, n = (-2, 0) if x == "V" else ((x[1], -1) if x[0] == "W" else (x[1] - 1, 0))
    z = zero
    for i, j in letters:
        r = u - m - i
        s = v - n - j
        if r >= 0 and s >= 0 and K[r, s]:
            z -= coef(x, i, j, r, s) * K[i, j] * K[r, s]
    return z


def G(p, x):
    return deriv(
        p, lambda i, j: anchor(x, i, j), 6 * a * B + b * C if x == "V" else zero
    )


def V(p):
    return G(p, "V")


def W(p, l):
    return G(p, ("W", l))


def Cj(p, l):
    return G(p, ("C", l))


def raisep(p, m):
    out = [p]
    for i in range(m):
        out.append(R(out[-1]))
    return out


def trans(f, l, g, h, k):
    # Couple lowest vectors of weights -l,-h to weight -l-h+2k.
    v = Q(1)
    fl = raisep(f, k)
    gl = raisep(g, k)
    z = zero
    for t in range(k + 1):
        z += v * fl[t] * gl[k - t]
        if t != k:
            v *= -Q((k - t) * (h - k + t + 1), (t + 1) * (l - t))
    return z


def echelon(p, base):
    while p:
        t = p.monomial(0)
        c = p.leading_coefficient()
        if t not in base:
            base[t] = p / c
            return True
        p = p - c * base[t]
    return False


@cache
def pos(e, k):
    if e < 0 or k < 0:
        return []
    if e == 0 and k == 0:
        return [(0, one)]
    if e < k or k == 0:
        return []
    out = []
    base = {}
    for b in range(1, e + 1):
        n = b + 3
        for l, f in pos(e - b, k - 1):
            for j in range(min(l, n) + 1):
                g = trans(f, l, K[0, n], n, j)
                if echelon(g, base):
                    out.append((l + n - 2 * j, g))
    return out


def specs(e, mu, k, s):
    # A cubic lowest vector is d^a I^b J^j Delta^(p/4).
    # The Rees inclusion requires a+j <= nc, the number of regular cubics.
    for np in range(e + 1):
        nc = k - np
        if nc < 0:
            continue
        degree = nc + 2 * s
        for l, f in pos(e, np):
            for j in range(2):
                for a in range(min(nc - j, (mu + l) // 3 - j) + 1):
                    for b in range((mu + l - 3 * (a + j)) // 2 + 1):
                        h = 3 * (a + j) + 2 * b
                        p = degree - a - 2 * b - 3 * j
                        if (
                            p < 0
                            or p % 4
                            or h + l < mu
                            or (h + l - mu) % 2
                            or abs(h - l) > mu
                        ):
                            continue
                        assert b + j + p // 2 >= s
                        yield a, b, j, p // 4, h, l, f, (l + h - mu) // 2


def allspec(incoming=False):
    for r in range(1, cap + int(incoming) + 2):
        s = P - 3 - r
        k = P
        e = cap + 1 - r + int(incoming)
        if s < 0:
            continue
        for step in range(1 if incoming else 2):
            mu = r + 1 - int(incoming) + 2 * step
            for item in specs(e, mu, k, s):
                yield r, step, *item


def columns(sp):
    for r, step, a_, b_, j, k, h, l, f, m in sp:
        g = d**a_ * I**b_ * J**j * Delta ** (k - df)
        z = trans(g, h, f, l, m) * F ** (r - 1)
        if step:
            z = R(z)
        yield z


def restrict(p):
    # These are just linear functionals for the rank lower bound.
    sub = {"g_0_3": 1, "g_1_2": 0, "g_2_1": 1}
    return p.subs(sub) + c * S(p).subs(sub)


def reduce_basis():
    prime = 1000003
    mon = {}
    zlist = []
    for z in columns(phi):
        assert not S(z)
        zlist.append(restrict(U(z)))
    inputs = list(columns(chi))
    for z in inputs:
        assert not S(S(z))
        zlist.append(restrict(z))
    for z in zlist:
        for t in z.monoms():
            mon.setdefault(t, len(mon))
    a = nmod_mat(len(mon), len(zlist), prime)
    for i, z in enumerate(zlist):
        for t, v in z.terms():
            a[mon[t], i] = int(v.p) * pow(int(v.q), -1, prime) % prime
    a, rank = a.rref()
    assert rank == len(chi)
    pivs = [next(j for j in range(len(zlist)) if a[i, j]) for i in range(rank)]
    remain = [inputs[j - len(phi)] for j in pivs if j >= len(phi)]
    return remain, rank - len(remain)


def kernel(xs, results):
    # Exact column elimination on tuples of polynomials, keeping the source.
    pivots = {}
    out = []
    for x, row in zip(xs, results):
        while True:
            j = next((i for i, f in enumerate(row) if f), None)
            if j is None:
                out.append(x)
                break
            f = row[j]
            key = (j, f.monomial(0))
            c = f.leading_coefficient()
            if key not in pivots:
                pivots[key] = (x / c, [f / c for f in row])
                break
            v, b = pivots[key]
            x = x - c * v
            row = [p - c * q for p, q in zip(row, b)]
    return out


def qs(p):
    L = [None, zero]
    for j in range(1, cap + 3):
        L.append((T(p, j) - U(L[-1])) / (j + 2))
    return L


def adj(p):
    L = qs(p)
    return [T(L[j + 1], j) - T(L[j], j + 1) for j in range(2, cap // 2 + 2)]


def w0(L):
    # Inverse of shear from weight +1 to -1 in equation (4).
    z = zero
    for i in range(3, len(L) + 1):
        p = L[i - 1].subs({"F": 0})
        if not p:
            continue
        assert not S(p)
        p = R(p)
        f = Q(i)
        for j in range(i + 1):
            z += f * K[i - j, j] * p
            p = R(p)
            if j < i:
                f *= Q(j + 1, (j + 2) * (i - j))
    assert S(z) == sum(
        (i * (i + 1) * K[i, 0] * L[i - 1].subs({"F": 0}) for i in range(3, len(L) + 1)),
        zero,
    )
    return z


def prolong(p, second=False):
    # Equation (4) of mixed-lift.md, including every polynomial remainder.
    L = qs(p)
    w = w0(L)

    def M(l):
        return (
            V(L[l])
            + sum(
                (
                    (i + l) * (i + l - 1) * K[i, 0] * L[i + l - 2]
                    for i in range(3, len(L) + 2 - l)
                ),
                zero,
            )
            - T(w, l)
        )

    E = 2 * W(L[2], 0) - T(M(2), 2)
    y2 = zero
    for i in range(cap):
        u = E.subs({"F": 0})
        z, rem = divmod(u, (i + 2) * A)
        yield rem
        y2 += F**i * z
        E = (E - u) / F - T(z, 2)
    yield E
    v = [(M(2) + F * y2) / 2]
    y = [None, -M(1) / F]
    for l in range(1, cap + 2):
        a0 = 2 * W(L[l], 0) - 2 * T(v[0], l)
        if l == 1:
            yield a0 - A * y[1]
        else:
            z, rem = divmod(a0, A)
            yield rem
            y.append(z)
            if l == 2:
                yield z - y2
            elif l > 2:
                v.append((M(l) + F * z) / (l * (l - 1)))
    v.extend([zero, zero])
    u, rem = divmod(2 * W(p, 0) - 2 * U(v[0]) - 6 * v[1], A)
    yield rem
    c0 = F * u - U(w) + V(p)
    c1 = (U(c0) - Cj(p, 0) + 3 * B * u) / 4
    c2 = (U(c1) - Cj(p, 1)) * Q(2, 3)
    yield U(c2) - Cj(p, 2)
    for l in range(1, cap + 2):
        for m in range(1, cap - l + 1):
            yield T(v[m], l) - W(L[l], m)
        for j, g in enumerate([c0, c1, c2]):
            if l + j > cap:
                continue
            res = (
                T(g, l)
                - Cj(L[l], j)
                - Q(3 * (l + j) * (l + j + 1), j + 1) * v[l + j - 1]
            )
            for i in range(3, len(L) + 1 - j - l):
                res += (
                    (i + l + j)
                    * (1 + Q(3 * (i + l), j + 1))
                    * K[i, 0]
                    * L[i + l + j - 1]
                )
            if j == 0:
                res += 3 * B * y[l]
            yield res
    for m in range(1, cap):
        yield U(v[m]) + (m + 3) * v[m + 1] - W(p, m)

    if not second:
        return
    # The next compatibility test, after solving (4).
    vw = V(v[0]) - W(w, 0)
    cw = Cj(v[0], 0) - W(c0, 0)
    for i in range(3, len(L)):
        for j in range(3, len(L) + 2 - i):
            n = i + j
            g = K[i, 0] * K[j, 0] * Q(n, 2)
            vw += (n - 1) * g * L[n - 2]
            if n - 1 < len(L):
                cw -= (1 + 3 * n) * g * L[n - 1]
    d2, rem = divmod(6 * B * vw + 2 * F * cw - A * (V(c0) - Cj(w, 0)), 4 * A)
    yield rem
    z = S(d2)
    for i in range(3, len(L)):
        z -= i * (i - 1) * (i + 1) * K[i, 0] * v[i - 2]
        for j in range(3, len(L) + 2 - i):
            n = i + j
            z += (n - 1) * (i * j + i * (i + 1)) * K[i, 0] * K[j, 0] * L[n - 2]
    yield z


def second_constraints(p):
    row = list(prolong(p, True))
    assert not any(row[:-2])
    return row[-2:]


def run(block, dimensions):
    global P, cap, df, chi, phi
    P = block
    cap = 22 - P
    chi = list(allspec())
    phi = list(allspec(True))
    assert len(chi) == dimensions["shear"]
    assert len(phi) == dimensions["incoming"]
    df = min(x[5] for x in chi + phi)
    candidates, incoming = reduce_basis()
    res = [P, df, len(chi), incoming]
    candidates = kernel(candidates, map(adj, candidates))
    res.append(len(candidates))
    candidates = kernel(candidates, (list(prolong(p)) for p in candidates))
    res.append(len(candidates))
    candidates = kernel(candidates, map(second_constraints, candidates))
    res.append(len(candidates))
    print(*res, flush=True)


if __name__ == "__main__":
    chars = run_path(str(Path(__file__).resolve().with_name("mixed-zero.py")))
    dimensions = chars["blocks"](11, 4, chars["potentials"]())
    assert all(k <= 22 or v["shear"] == 0 for k, v in dimensions.items())
    print(
        "P Delta_power shear incoming_rank_lower after_adjacent after_grade_one after_grade_two_test"
    )
    for block in (22, 21, 20, 19, 18):
        run(block, dimensions[block])
