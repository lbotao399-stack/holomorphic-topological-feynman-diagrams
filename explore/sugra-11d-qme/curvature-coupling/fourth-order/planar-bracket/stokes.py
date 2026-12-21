"""Test angular transgression on nonsymmetric ghost labels."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import fmpq, fmpz_mpoly_ctx

lib = run_path(str(Path(__file__).resolve().with_name("endpoint.py")))
B, angle, sgn = [lib[key] for key in ("B", "angle", "sign")]
ctx = fmpz_mpoly_ctx.get(("a", "b", "c", "u", "v", "w", "x"))
a, b, c, u, v, w, x = ctx.gens()
weights = (a, b, c)
tail = (u, v, w, x)
p = (1, 0)
q = (0, 1)
r = (2, 3)


def add(*vals):
    return tuple(sum(row) for row in zip(*vals))


def mul(k, v):
    return tuple(k * v0 for v0 in v)


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def det4(cols):
    return sum(
        sgn(perm) * prod(col[i] for i, col in zip(perm, cols))
        for perm in permutations(range(4))
    )


def label0(p):
    return 1


def label1(p):
    return p[1]


def label2(p):
    return p[0]


def cyc(vals):
    return [vals[i:] + vals[:i] for i, _ in enumerate(vals)]


def bell(z):
    return fmpq(int(z.numerator), int(z.denominator))


@cache
def angular(op, i, j, k):
    if op == "M":
        val = B(2 * i + 1, 2 * j + 1) * B(2 * i + 2 * j + 2, 2 * k + 1) / 8
    elif op == "H":
        val = (
            Q(factorial(i) * factorial(j) * factorial(k), 4 * factorial(i + j + k + 2))
            - angle(k, i, j) / 2
        )
    else:
        if op == "A":
            i, j, k = j, k, i
        val = B(2 * i + 1, 2 * j + 1) * B(2 * i + 2 * j, 2 * k + 3) / 4
    return bell(val)


def integrate(op, shape, poly):
    ans = 0
    for z, t in poly.terms():
        i, j, k, *powers = map(int, z)
        d = 1
        for count in shape:
            if count == 1:
                d *= powers[0] + 1
            elif count == 2:
                d *= (powers[1] + 1) * (powers[0] + powers[1] + 2)
            powers = powers[count:]
        ans += angular(op, i, j, k) * fmpq(t, d)
    return ans


def chamber(op, inputs, shape, order):
    """Form the four current derivatives on one ordered list of tails."""
    common = op in ("R", "M")
    ys = list(inputs) + ([mul(-1, add(*inputs))] if common else [])
    means = []
    cols = []
    starts = []
    k = 0
    for j, count in enumerate(shape):
        starts.append(k)
        mean = (0, 0)
        for _ in range(count):
            wave = ys[order[k]]
            mean = add(mean, mul(tail[k], wave))
            cols.append(mul(a - int(j == 0), wave) + mul(b - int(j == 1), wave))
            k += 1
        means.append(mean)
    total = add(*means)
    da = total + (0, 0)
    db = (0, 0) + total
    if op == "M":
        density = det4(cols)
    elif op == "H":
        density = det4([da, db] + cols)
    else:
        density = -b * det4([db] + cols) + (b + c if op == "A" else -a) * det4(
            [da] + cols
        )
    if not density:
        return None
    paths = [add(mul(z, total), mul(-1, m)) for z, m in zip(weights, means)]
    factors = [det(*paths[:2])]
    outputs = paths.copy()
    for j, count in enumerate(shape):
        for t in range(starts[j], starts[j] + count):
            h = order[t]
            incoming = outputs[j]
            outputs[j] = add(incoming, ys[h])
            if h == len(inputs):
                probes = (mul(-1, outputs[j]), incoming)
            else:
                factors.append(det(incoming, ys[h]))
    if common:
        factors.append(det(*outputs[:2]))
    else:
        probes = tuple(outputs)
    return sgn(order) * density, probes, factors


def ms(vals, top):
    f = prod(vals)
    return [f] + ([f * sum(v * v for v in vals)] if top else [])


def unit(op, inputs, top, *tests):
    """Integrate a cochain. Order one below is the coefficient times 24."""
    common = op in ("R", "M")
    t = len(inputs) + int(common)
    total = [0, 0]
    for shape in product(range(3), repeat=3):
        if sum(shape) != t:
            continue
        for order in permutations(range(t)):
            if common and (not shape[2] or t - 1 not in order[-shape[2] :]):
                continue
            x = chamber(op, inputs, shape, order)
            if x is None:
                continue
            density, probes, factors = x
            for test in tests:
                scalar, extra = test(*probes)
                for i, poly in enumerate(ms(factors + extra, top)):
                    total[i] += integrate(op, shape, poly * density * scalar)
    return [z / (2 if common else 1) for z in total]


def pair_nested(inputs, top, f, g, h):
    """Compose the two triangle operations by direct resistance integrals."""
    total = [0, 0]
    for p, q, r in cyc(inputs):
        first = add(mul(u, p), mul(v, q))
        m = add(p, q, mul(-1, first))
        for k, y in [(first, m), (m, first)]:
            z = det(p, q)
            for s, other, left in [(y, k, True), (k, y, False)]:
                n = det(s, r)
                t = add(mul(w, s), mul(x, r))
                j = add(s, r, mul(-1, t))
                scalar = (
                    f(other) * (g(t) * h(j) + g(j) * h(t))
                    if left
                    else h(other) * (f(t) * g(j) + f(j) * g(t))
                )
                for i, poly in enumerate(
                    ms([u * z, (1 - v) * z, w * n, (1 - x) * n], top)
                ):
                    for exps, coef in (scalar * poly * z * n).terms():
                        _, _, _, i1, i2, j1, j2 = map(int, exps)
                        total[i] += fmpq(
                            coef,
                            4 * (i1 + 1) * (i1 + i2 + 2) * (j1 + 1) * (j1 + j2 + 2),
                        )
    return total


def check(inputs, top, f=label0, g=label1, h=label2):

    def attach(k, y):
        return f(k) * g(y), []

    def three(k, y, z):
        return f(k) * g(y) * h(z), []

    def left(k, y, z):
        return f(add(k, y)) * g(z), [det(k, y)]

    def right(k, y, z):
        return f(k) * g(add(y, z)), [det(y, z)]

    M = unit("M", inputs, top, attach)
    T1 = unit("C", inputs, top, left)
    T2 = unit("A", inputs, top, right)
    head = unit("C", inputs, top, three)
    tail = unit("A", inputs, top, three)
    P = pair_nested(inputs, top, f, g, h)
    dR = [0, 0]
    Rs = [0, 0]
    dH = [0, 0]
    Hs = [0, 0]
    for p, q, r in cyc(inputs):
        m = add(p, q)
        dr = unit("R", (m, r), top, lambda k, y, p=p, q=q: (f(k) * g(y), [det(p, q)]))
        dh = unit("H", (m, r), top, lambda k, y, z, p=p, q=q: (f(k) * g(y) * h(z), [det(p, q)]))
        rs = unit(
            "R",
            (p, q),
            top,
            lambda k, y, r=r: (f(add(k, r)) * g(y), [det(k, r)]),
            lambda k, y, r=r: (f(k) * g(add(y, r)), [det(y, r)]),
        )
        hs = unit(
            "H",
            (p, q),
            top,
            lambda k, y, z, r=r: (f(add(k, r)) * g(y) * h(z), [det(k, r)]),
            lambda k, y, z, r=r: (f(k) * g(add(y, r)) * h(z), [det(y, r)]),
            lambda k, y, z, r=r: (f(k) * g(y) * h(add(z, r)), [det(z, r)]),
        )
        for i in range(top + 1):
            dR[i] -= dr[i]
            Rs[i] -= rs[i]
            dH[i] -= dh[i]
            Hs[i] -= hs[i]
    for i in range(top + 1):
        der = dR[i] + Rs[i] + (T1[i] - T2[i]) / 2
        assoc = dH[i] + Hs[i] + P[i]
        assert M[i] + der == 0 and head[i] - tail[i] == assoc
        assert all(
            [M[i], dR[i], Rs[i], T1[i], T2[i], T1[i] - T2[i], assoc, dH[i], Hs[i], P[i]]
        )
        print("derivation", i, M[i], dR[i], Rs[i], (T1[i] - T2[i]) / 2)
        print("associator", i, assoc, dH[i], Hs[i], P[i])


def forms():
    # Pull back the angular forms by a=x^2, b=y^2, c=1-x^2-y^2.
    x, y = sp.symbols("x y", positive=True)
    z = sp.sqrt(1 - x * x - y * y)

    def coefficient(i, j, k, d):
        return k * (i * j.diff(d) - j * i.diff(d)) / (i * i + j * j)

    ax, ay = [coefficient(x, y, z, d) for d in (x, y)]
    assert not sp.simplify(ay.diff(x) - ax.diff(y) + 1 / z)
    for d in x, y:
        phi = sp.atan(x * z / y)
        assert not sp.simplify(
            phi.diff(d) + coefficient(x, y, z, d) - coefficient(y, z, x, d)
        )
    print("angular curvature and change of frame passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    forms()
    joined = unit("M", (p, q, r), 1, lambda k, y: (1, [det(k, y)]))
    # The integral has the 1/2 path divisor. The exterior differential
    # contributes -1/2, and the stored theta values are scaled by 32.
    measured = [16 * z for z in joined]
    assert measured == [fmpq(1292, 6435), fmpq(66026123, 48498450)]
    print("weighted root", *measured)
    check((p, q, r), 1)
    print("second momenta and nonlinear tests")
    check(((-2, 1), (1, 2), (2, -3)), 1, lambda k: 2*k[0] - 3*k[1] + 1,
          lambda k: k[0]*k[1] - k[1], lambda k: k[1]**2 + k[0])
