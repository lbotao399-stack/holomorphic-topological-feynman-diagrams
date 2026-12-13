"""Independent exact checks for the fourth order perpendicular swap."""

import hashlib
import json
from functools import lru_cache
from itertools import combinations, permutations
from math import prod
from pathlib import Path

from flint import fmpz_mpoly_ctx

K4 = Path(__file__).resolve().parents[2] / "explore/line-defects/4d-cs-crossing/fourth/k4"
names = "xyzsvt"
ctx = fmpz_mpoly_ctx.get(tuple(names))
x, y, z, s, v, t = R = ctx.gens()
edges = ((0, 3), (1, 3), (2, 3), (1, 2), (0, 1), (0, 2))
indices = tuple(range(6))


def connected(chosen):
    reached = {0}
    for _ in range(3):
        for i in chosen:
            a, b = edges[i]
            if a in reached or b in reached:
                reached.update([a, b])
    return len(reached) == 4


G = sum(
    prod(R[j] for j in indices if j not in chosen)
    for chosen in combinations(indices, 3)
    if connected(chosen)
)
Q = x + y + v
W = t + s + v
Y, Z, S = (G.derivative(j) for j in (1, 2, 3))
a, b = x * W + t * v, t * Q + x * v
b1 = v * (t + x + z) + t * x
p1, p2 = s * b1, z * a
assert G == y * Y + p1 + p2
assert Y == (t + s + v) * (t + z + x) - t * t and Z == Q * W - v * v
assert Y * Z - a * a == G * W and S * Z - b * b == G * Q
J6 = v * y * (y**2 * Y**2 + 3 * y * Y * (p1 + p2) + 6 * p1 * p2)
minus_A6 = (2 * v * z**3 * a * Z, -2 * x * s**3 * b1 * b)
d = (G, Q, Y, Z)


def check_paired():
    # Build paired.md's gap matrices with all conductances scaled by the
    # product of the resistances, then remove their homogeneous weights.
    pi = prod(R)
    A, B, C, D, K, H = (pi // j for j in (x, y, t, s, v, z))
    m, n = B + D + K, A + C + K
    det = m * n - K * K
    w = (m * C + K * D, K * C + n * D)
    g = A * w[0] + B * w[1] + H * det
    assert det == pi * z * (G - z * Z) and g == pi**2 * G
    assert det * A * B * C * D == v * z**2 * (G - z * Z) * pi**4
    for r, h, i, j in ((B, w[1], Y, a), (D, K * A + n * B, S, b)):
        # The two extrema of the gap are 2 and 1 on both lines.
        assert H * (g - H * det) == pi**3 * Z
        assert (g * (det * r - r * r * n) - (r * h) ** 2) == pi**3 * i * det
        assert H * r * h == pi**3 * j
    swap23 = (t, s, z, y, v, x)
    swap13 = (v, y, s, z, x, t)
    for f, f0, f1 in zip(
        (G, z, v, a, b, Q, Y, S, Z), (G, z, v, b, a, W, S, Y, Z), (G, s, x, b1, b, Q, Y, Z, S)
    ):
        assert f.compose(*swap23) == f0 and f.compose(*swap13) == f1
    assert Y.derivative(2) == W and S.derivative(2) == Q


@lru_cache(None)
def weights(m):
    return tuple(sum(int(k) for i, k in enumerate(m) if mask >> i & 1) for mask in range(64))


def minima(poly):
    rows = [weights(m) for m in poly]
    return tuple(map(min, zip(*rows)))


def greedy(polys, domain):
    vals = [minima(p) for p in polys]
    assert all(c > 0 for p in polys for _, c in p.terms())
    masks = [sum(1 << i for i in S) for n in range(1, len(domain)) for S in combinations(domain, n)]
    for order in permutations(domain):
        chain = [sum(1 << j for j in order[:n]) for n in range(1, len(domain))]
        for f, lim in zip(polys, vals):
            assert any(all(weights(m)[r] == lim[r] for r in chain) for m in f)
    return masks, vals, len(domain)


def excess(num, powers, box):
    masks, vals, dimension = box
    assert all(
        sum(m) * 2 == sum(h * val[-1] for h, val in zip(powers, vals)) - 2 * dimension for m in num
    )
    return min(
        2 * (r.bit_count() + k) - sum(h * val[r] for h, val in zip(powers, vals))
        for r, k in enumerate(minima(num))
        if r in masks
    )


def certificate():
    data = (K4 / "swap-field.json").read_bytes()
    obj = json.loads(data)
    assert "".join(obj["variables"]) == names
    field = [ctx.from_dict({tuple(map(int, k.split())): c for k, c in a.items()}) for a in obj["terms"]]
    scale = obj["scale"]
    assert len(field) == 6 and all(sum(m) == 7 for p in field for m in p)
    bulk = greedy(d, indices)
    powers = (6, 2, 1, 1)
    margins = [excess(n, (6, 2, 3, 1), bulk) for n in (J6, *minus_A6)]
    diff = 0
    derivative = []
    traces = []
    for i, p in enumerate(field):
        # Check convergence separately for each differentiated term.
        dp = p.derivative(i)
        terms = [2 * dp * prod(d)]
        checks = [excess(dp, powers, bulk)]
        for j, h in enumerate(d):
            num = p * h.derivative(i)
            if num:
                checks.append(excess(num, [k + 2 * (a == j) for a, k in enumerate(powers)], bulk))
                terms.append(-powers[j] * num * prod(f for a, f in enumerate(d) if a != j))
        diff += sum(terms)
        other = tuple(j for j in indices if j != i)
        # fixed other edges, decay order at infinity
        infinity = 2 * (5 + min(weights(m)[63 ^ (1 << i)] for m in p)) - sum(
            k * val[63 ^ (1 << i)] for k, val in zip(powers, bulk[1])
        )
        # homogeneous degree -5 gives V_i(R_i) = O(R_i^(-infinity/2))
        derivative.append([len(p), checks, infinity])
        trace = p.subs({names[i]: 0})
        normal = (
            -18 * t * t * v * v * y * y * z,
            0,
            0,
            0,
            -2 * s * t * t * x * x * (-23 * s + 44 * y) * (x + y),
            -2 * s * v * v * x * (7 * s * v * (x + z) + (7 * s + 10 * v) * x * x),
        )[i]
        assert 3 * trace == scale * normal
        if trace:
            face = greedy([h.subs({names[i]: 0}) for h in d], other)
            traces.append([names[i], len(trace), excess(trace, powers, face)])
    assert (
        min(margins) > 0
        and all(min(c + [r]) > 0 for _, c, r in derivative)
        and all(r > 0 for _, _, r in traces)
    )
    assert diff == scale * (J6 + sum(minus_A6)) * G * Q * Z
    return dict(
        field_sha256=hashlib.sha256(data).hexdigest(),
        num_terms=len(diff),
        bulk_twice_margins=margins,
        components_terms_twice_margins_decay=derivative,
        normal_terms_twice_margins=traces,
    )


def faces():
    import sympy as sy

    a, b, r, l, w, X, U, V, T, res_z, eta = sy.symbols("a b r l w X U V T Z eta")
    ring = sy.symbols(" ".join(names))

    # Square only nonnegative radical factors. Compare signed polynomials outside them.
    def field(h, values):
        return sy.factor(
            sy.sympify(str(h).replace("^", "**")).subs(dict(zip(ring, values)), simultaneous=True)
        )

    def jac(old, new):
        return sy.factor(sy.Matrix(old).jacobian(new).det())

    def equal(g, h):
        assert sy.factor(g - h) == 0

    # x=0, coordinates (a,b,r,l) in place of (v,z,s,t)
    c = a / r
    W = c / r
    t = l * W
    z = t * (l / b - 1)
    s = W * (1 - r - l)
    point = (0, 1 - c, z, s, c, t)
    g = field(G, point)
    rad = field(Y, point) * field(Z, point)
    equal(g, W * t * l * (1 - a - b) / b)
    volume = jac((c, z, s, t), (a, b, r, l))
    first = (1 - a / r) ** 2 * (1 - b / l) / (r * l * (1 - a - b) ** 3)
    equal(
        (volume * t**2 * c**2 * (1 - c) ** 2 * z / g**3 / first) ** 2, rad * a * b / ((1 - a) * (1 - b))
    )
    A, B, M = sy.symbols("alpha beta m")
    L = w / M
    odds = (A * M / (1 + A * M), B * L / (1 + B * L), M / (1 + M), L / (1 + L))
    sub = dict(zip((a, b, r, l), odds))
    equal((a * b / ((1 - a) * (1 - b))).subs(sub), A * B * w)
    equal(
        jac(odds, (A, B, M, w)) * first.subs(sub),
        (1 - A) ** 2 * (1 - B) / ((1 - A * B * w) ** 3 * (1 + A * M) * (1 + M) * (M + w)),
    )

    # t=0
    s = V * (1 - U) / U
    z = X * (1 - eta) / eta
    point = (X, 1 - V - X, z, s, V, 0)
    g = field(G, point)
    c = 1 - U * V
    equal(g, (s + V) * X * (c - X * eta) / eta)
    volume = -jac((s, z), (eta, U))
    top = s * V**2 * X * (7 * s * V * (X + z) + (7 * s + 10 * V) * X**2)
    target = V * (1 - U) * (7 * (1 - U) * V + (7 + 3 * U) * X * eta) / (c - X * eta) ** 3
    equal((volume * top / g**3 / target) ** 2, field(Y, point) * field(Z, point) * eta / (c * X))
    p = sy.symbols("p")
    v0 = (1 - p) / (1 - p * U)
    equal(((1 - V) / c).subs(V, v0), p)
    equal(((1 - U) ** 2 * V**2 / c**3).subs(V, v0) * (-v0.diff(p)), (1 - p) ** 2 / (1 - p * U))
    equal(((1 - U) * V / c**2).subs(V, v0) * (-v0.diff(p)), (1 - p) / (1 - p * U))

    # v=0
    t = T / l
    s = T / (1 - l)
    point = (X, 1 - X, res_z, s, 0, t)
    equal(field(G, point), (s + t) * (X + res_z + T - X**2))
    equal(field(Y, point) * field(Z, point), (s + t) ** 2 * (X + res_z + T))
    equal(jac((s, t), (l, T)) * s * t * t / (s + t) ** 4, 1 - l)
    return ["x", "t", "v"]


def fusion():
    import sympy as sy
    from sympy import Rational as rat

    k, H, L, N, pi2, z3 = sy.symbols("k H L N pi2 z3")
    c = (k - rat(1, 2)) * (k + rat(1, 2)) / 2
    beta = lambda i, j: sy.factorial(j) / prod(k + i + r for r in range(j + 1))
    xterm = beta(0, 1) * (beta(0, 1) * L - (k**-2 - (k + 1) ** -2) / 2)
    vterm = 22 * beta(0, 1) ** 2 - rat(23, 2) * beta(1, 0) * beta(-1, 2)
    dm, d0, dp = (H - 1 / k) / (k - 1), H / k, (H + 1 / (k + 1)) / (k + 1)
    tterm = 7 * beta(-1, 0) * beta(0, 0) * (dm - 2 * d0 + dp) + beta(0, 0) * beta(1, 0) * (
        7 * (d0 - dp) + 3 * (dm - d0 - beta(0, 1))
    )
    total = sy.cancel(c * (2 * xterm + rat(2, 9) * (vterm + tterm)))

    # Local partial fractions move both shifted poles to the origin. Extract
    # the harmonic and trigamma coefficients first, then the rational part.
    def move(f):
        primitive = 0
        center = 0
        for addend in sy.Add.make_args(sy.apart(f, k)):
            (pole,) = sy.solve(sy.denom(addend), k)
            assert pole in (-1, 0, 1)
            center += addend.subs(k, k + pole)
            if pole == 1:
                primitive += addend
            if pole == -1:
                primitive -= addend.subs(k, k - 1)
        assert sy.cancel(f - primitive + primitive.subs(k, k + 1) - center) == 0
        return primitive, center

    def forward(f):
        return f.subs({k: k + 1, H: H + 1 / (k + 1), L: L - 1 / k**2}, simultaneous=True)

    def diff(f):
        return f - forward(f)

    prim = main = 0
    for q in (H, L):
        a, b = move(total.diff(q))
        prim += a * q
        main += b * q
    rem = sy.cancel(total - main - diff(prim))
    assert rem.free_symbols == {k}
    a, b = move(rem)
    prim += a
    main = sy.expand(main + b)
    assert sy.cancel(total - main - diff(prim)) == 0
    half = {k: rat(1, 2), L: pi2 / 2}
    correction = sy.expand((forward(prim) - main).subs(half))
    assert correction.free_symbols == {pi2} and sy.expand(main * k**3).as_poly(k).degree() == 1
    assert sy.expand(main * k**3).as_poly(k, H, L).total_degree() == 2
    grouped = sy.Poly(sy.expand(main * k**3), k, H, L).as_dict()
    moments = {(1, 0, 0): pi2 / 2, (0, 0, 0): 7 * z3, (1, 1, 0): 7 * z3 / 2, (1, 0, 1): 5 * pi2**2 / 24}
    assert set(grouped) == set(moments)
    final = sy.expand(correction + sum(grouped[r] * moments[r] for r in grouped))
    gap = sy.expand(final - (2 - pi2 / 6) / 3)
    u = 3 * gap / (16 * pi2) - 5 * pi2 / 256 - 7 * z3 / (64 * pi2) + rat(23, 384) + 45 / (32 * pi2)
    assert sy.cancel(u) == 0
    # Determinant comparison at x=1/2 via scalar exponentiation,
    # t = h/(1-Nh/4), using terms through power three of log(scalar).
    f = -1 / N
    g = rat(1, 2) + f**2 / 2
    j = -(N * N + 1) / (6 * N) + f / 2 + f**3 / 6
    swap = sy.expand((N / 4) ** 3 + 3 * f * (N / 4) ** 2 + 3 * g * (N / 4) + j)
    assert swap == N**3 / 64 + N / 48 - 7 / (24 * N) - 1 / (6 * N**3)
    return dict(
        primitive_remainder=str(main),
        correction=str(correction),
        faces=str(final),
        J_minus_32pi2A_over3=str(gap),
        swap=str(swap),
    )


if __name__ == "__main__":
    check_paired()
    print(json.dumps({**certificate(), "face_jacobians": faces(), **fusion()}, indent=2))
