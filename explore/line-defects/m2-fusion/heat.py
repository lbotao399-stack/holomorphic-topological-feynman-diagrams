"""Independent exact checks of 1705.02500 §9.3, 2408.15732 (3.4), 2309.16929 (A3)."""

from fractions import Fraction as Q
from itertools import pairwise, permutations, product
from math import factorial

import sympy as sp


def orientation(letters):
    return (-1) ** sum(x > y for i, x in enumerate(letters) for y in letters[i + 1 :])


def normalization():
    z = sp.I
    # Real coordinate order (t, Re w, Im w, Re z, Im z).
    top = sp.Matrix(
        [
            [0, 1, z, 0, 0],
            [0, 0, 0, 1, z],
            [1, 0, 0, 0, 0],
            [0, 1, -z, 0, 0],
            [0, 0, 0, 1, -z],
        ]
    ).det()
    assert top == 4
    pi = sp.pi
    heat = sp.gamma(sp.Rational(5, 2)) / (2 * top * pi ** sp.Rational(5, 2))
    printed = 3 / (8 * pi)
    assert sp.simplify(heat - 3 / (32 * pi**2)) == 0
    assert sp.simplify(-printed / (4 * pi * heat)) == -1
    sphere = sp.simplify(-printed * top * (8 * pi**2 / 3) / (4 * pi))
    assert sphere == -1
    # dt0 B0 Ω dt dt1 B1 in the order dt0 dt1 Ω dt B0 B1.
    order = orientation([0, 5, 2, 3, 4, 1, 6])
    assert order == -1
    line = sp.sqrt(pi) * sp.gamma(2) / sp.gamma(sp.Rational(5, 2))
    # For z^2 the angular integral at fixed x leaves 2 z_center |delta z|^2.
    # Radial integral of |delta z|^2/(|delta w|^2+|delta z|^2+D)^4 times D.
    radial = sp.simplify(pi**2 * sp.gamma(1) / sp.gamma(4))
    for propagator, vertex, expected in (
        (printed, -1 / (4 * pi), 1 / pi),
        (-heat, -1, 1 / (4 * pi**2)),  # Ω = dz dw
    ):
        coefficient = sp.simplify(
            order * vertex * top * (2 * propagator * line) ** 2 * sp.gamma(4) * radial
        )
        assert coefficient == expected
    print("volume", top, "heat r^-5", heat, "printed (2.5) mass", sphere)
    print("fusion W^-1: printed", 1 / pi, "heat", 1 / (4 * pi**2))


def jets():
    s, t, u, v, bs, bt, bw = sp.symbols("s t u v bs bt bw")
    base = bw / ((v - u) * bw + (t - s) * (bt - bs))
    test = (s + t) * base
    pair = test.diff(s, v) - test.diff(u, t)
    zero = {s: 0, t: 0, bs: 0, bt: 0}
    base = sp.cancel(base.subs(zero))
    pair = sp.factor(pair.subs(zero))
    assert sp.cancel(pair + 2 / (v - u) ** 2) == 0
    count = 0
    for m, n in product(range(10), repeat=2):
        for fn, shift, multiplier in [(base, 0, 1), (pair, 1, -2)]:
            out = fn.diff(u, m, v, n).subs({u: 0, v: 3}) / (factorial(m) * factorial(n))
            pred = Q(
                multiplier * (-1) ** n * factorial(m + n + shift),
                3 ** (m + n + shift + 1) * factorial(m) * factorial(n),
            )
            assert out == pred, (m, n, out, pred)
            count += 1
    print("divided jets", count, "pair W^-2 =", -2)


def wick_sign(i, j, k):
    # Tail/head edges 01, 23, 45. Ghost outputs 6,7. Endpoints 0,5.
    top = [0, 1, 2]
    masks = [
        [],
        [a for a in top if a != i],
        [i],
        [k],
        [a for a in top if a != k],
        [],
        [],
        [],
    ]
    words = [[0], [5], [1, 6, 2], [3, 7, 4]]
    odd = []
    sign = 1
    for word in words:
        local = []
        for h in word:
            if len(masks[h]) % 2 == 0:
                odd.append(h)
                local.append(-1)
            local.extend(masks[h])
        sign *= orientation(local)
    # Compare left contractions in the order 01 23 45 followed by outputs 67.
    sign *= orientation(odd)
    for h, missing in zip((0, 2, 4), (i, j, k)):
        tail, head = masks[h : h + 2]
        assert sorted(tail + head + [missing]) == top
        sign *= (-1) ** (missing + len(head) + len(tail) * (1 + len(head)))
        sign *= orientation(tail + head)
    return sign


def discontinuity():
    times = sp.symbols("u1:4", positive=True)
    total = sum(times)
    e = sp.Symbol("e", positive=True)
    # Real mean, complex covariances against z(U) and w(V), divided by edge times.
    # Oriented differences are -U, U-V, V-e.  U=-d1 and V=e+d3.
    rows = [
        [
            -e / (2 * total),
            4 * (times[0] / total - int(r == 0)),
            4 * (int(r == 2) - times[2] / total),
        ]
        for r in range(3)
    ]
    terms = []
    for i, j, k in permutations(range(3)):
        sign = wick_sign(i, j, k)
        assert sign == orientation([i, j, k])
        terms.append(sign * rows[0][i] * rows[1][j] * rows[2][k])
    # Two integrations have volume 4 each. Three propagators have volume 1/4 each.
    amplitude = sp.cancel(sum(terms) / 4)
    assert sp.cancel(amplitude + 2 * e / total) == 0
    # Total-time simplex has volume T^2/2. Last factor is the integral of
    # T^(-3/2) exp(-e^2/(4T)). The jump is twice the positive-e value.
    jump = sp.simplify(
        2
        * amplitude
        * total
        / 2
        * (4 * sp.pi) ** (-sp.Rational(5, 2))
        * (2 / e)
        * sp.gamma(sp.Rational(1, 2))
    )
    assert jump == -1 / (8 * sp.pi**2)
    print(
        "signed Wick terms",
        len(terms),
        "density",
        amplitude,
        "jump on ordered nested ad",
        jump,
    )
    # Endpoint multiplication coefficient is half the symmetric odd jump.
    # tr(H{ad_X,ad_Y}H) is minus four times the DDCA PBW quadratic.
    print("PBW quadratic", -2 * jump)


def mult(*args):
    if None in args or any(x[1] != y[0] for x, y in pairwise(args)):
        return None
    return (args[0][0], args[-1][1])


def trace(*args):
    r = mult(*args)
    return int(r is not None and r[0] == r[1])


def matrix(n):
    units = list(product(range(n), repeat=2))
    dual = [(u, u[::-1]) for u in units]
    checked = [0, 0, 0]
    wrong = [0, 0, 0]
    for u, x, y in product(units, repeat=3):
        # (5.4) uses E_b^a in row a, column b.
        a, b = u
        printed = sum(
            trace(x, (r, b)) * trace(y, (a, r)) - trace(y, (r, b)) * trace(x, (a, r))
            for r in range(n)
        )
        comm = -sum(trace(x, p) * (trace(y, q, u) - trace(y, u, q)) for p, q in dual)
        assert printed == comm == trace(u, x, y) - trace(u, y, x)
        checked[0] += 1
        wrong[0] += int(printed != -comm)
    for x, y in product(units, repeat=2):
        u = [mult(x, y), mult(y, x)]
        # Ordered part of (A3), n=1, multiplied by 2, keeping uncontracted slots.
        terms = [(2, mult(x, p), mult(y, q)) for p, q in dual]
        terms += [(-1, mult(z, p), q) for p, q in dual for z in u]
        terms = [(c, p, q) for c, p, q in terms if p is not None and q is not None]
        for h in units:
            # Linear part of (A3), multiplied by 4, from ordering of its products.
            direct = (
                2 * n * sum(trace(h, z) for z in u)
                - 4 * trace(y) * trace(h, x)
                + sum(c * (trace(h, p, q) - trace(h, q, p)) for c, p, q in terms)
            )
            pred = (
                n * sum(trace(h, z) for z in u)
                - 2 * (trace(y) * trace(h, x) + trace(x) * trace(h, y))
                + 2 * trace(x, y) * trace(h)
            )
            assert direct == pred
            checked[1] += 1
            wrong[1] += int(
                direct
                != 2 * n * sum(trace(h, z) for z in u) - 4 * trace(y) * trace(h, x)
            )
            for k in units:
                nested = sum(
                    trace(h, a, b, k)
                    - trace(h, a, k, b)
                    - trace(h, b, k, a)
                    + trace(h, k, b, a)
                    for a, b in [(x, y), (y, x)]
                )
                pbw = sum(
                    c * (trace(h, p) * trace(k, q) + trace(k, p) * trace(h, q))
                    for c, p, q in terms
                )
                assert nested == -pbw
                checked[2] += 1
                bad = sum(
                    c
                    * (1 if c > 0 else 2)
                    * (trace(h, p) * trace(k, q) + trace(k, p) * trace(h, q))
                    for c, p, q in terms
                )
                wrong[2] += int(nested != -bad)
    if n > 1:
        assert all(wrong)
    print(
        "K",
        n,
        "coproduct linear quadratic",
        checked,
        "transpose unconverted doubled",
        wrong,
    )


if __name__ == "__main__":
    normalization()
    jets()
    discontinuity()
    for rank in range(1, 5):
        matrix(rank)
