"""Mixed octahedral insertion touching one exterior corner."""

from math import isqrt, comb
from flint import fmpq_poly as Pol
import json
from terminal31 import Q, Jet, tri, link_star, lin, M, prod

F0 = (1, 6, 4)
T13 = tri.tri(4)[13]
T = tri.star(tri.key([(0, 1, 4)] + [F for F in T13 if 3 not in F]), F0, 3)
assert len(T) == 9


def weights(h, s, l, u, v, z, e, x, t, p, q):
    """Direct positive weights. Here l=lambda and e=eta."""
    a = (1 - h) * p / (1 - h * p)
    b = (1 - h) * q / (1 - h * q)
    y = h / (1 - h)
    r = p * (1 - q) / (q * (1 - p))
    U = l * x / a
    V = l * (1 - x) / b
    W = l * x * (1 - x) * t / (b * (1 - a) * (1 - ((1 - x) * r + x) * t))
    Aq = (l * x - W * (b - a)) / (1 - a)
    Bq = (l * (1 - x) + W * (b - a) - e) / (1 - b)
    psi = [1, 1, 1, 1, 1 / (1 - h), 1 / (1 - p * h), 1 / (1 - q * h)]
    E = {
        (1, 3): y * (1 - s) / s,
        (3, 4): y * (1 - e),
        (3, 6): y * e,
        (0, 4): (1 - l) * z,
        (1, 4): (1 - l) * (1 - z),
        (0, 5): U * u,
        (2, 5): U * (1 - u),
        (1, 6): V * v,
        (2, 6): V * (1 - v),
        (4, 5): Aq,
        (4, 6): Bq,
        (5, 6): W,
    }
    return [psi[i] * psi[j] * E[i, j] for i, j in tri.diags(T)]


def beta(h, s, l, u, v, z, e, x, t, p, q):
    """Fixed-position curvature, position Jacobian and root position map."""
    f = 1 - h
    a = f * p / (1 - h * p)
    b = f * q / (1 - h * q)
    d = 1 - b
    r = p * (1 - q) / (q * (1 - p))
    al = (1 - x) * r * t
    be = x * t
    tau = 1 - al - be
    L = l * (1 - x) / (1 - be)
    mm = L * be
    rho = d + b / L
    D1 = 1 - e * rho
    P = 1 - e * d
    E = 1 - h * e * d
    Y = lin(l, lin(x, (u, 0), (0, v)), (z, 1 - z))
    A, B = Y
    C = 1 - A - B
    V = lin(be, (u, 0), (0, v))
    J0 = A * (1 - sum(V)) - C * V[0]
    chi = tuple(e * (a - b) / D1 for a, b in zip(Y, V))
    J = (-b * chi[0] / (l * (1 - x)), v - b * chi[1] / (l * (1 - x)))
    Ye = tuple(a + d * b for a, b in zip(Y, chi))
    Ue = lin(1 - al, (u, 0), J)
    Ve = lin(be, (u, 0), J)
    Wr = lin(s, Y, (0, 1))
    Wq = lin(f, Ye, Wr)
    Wu = lin(p, Wq, Ue)
    Wv = lin(q, Wq, Ve)
    dj = u * (1 - sum(Ve)) + (r * (1 - be) / al - 1) * (1 - u) * Ve[0]
    assert dj == ((1 - e) * u * C - e * b * (r * (1 - be) / al - 1) * (1 - u) * A) / (
        L * D1
    )
    vol = (
        f**2
        * (1 - p) ** 2
        * (1 - q) ** 2
        * s
        * d
        * J0
        / D1**3
        * (r * t * tau * J[1] * L / l)
        * (1 - l)
        * dj
    )
    norm = s / h / f**3 * (l / (1 - p) / q) ** 2 * x * (1 - x) * D1 / r / tau
    S = f**2 / P * (1 - h * s * P / f)
    j = (f * B + h * P * Wr[1]) / (P * (1 - q) * (1 - be) * J[1])
    T = ((f + h * s * P) * A * C - e * (1 - e) * f * d * J0 / D1) / (
        (1 - q) * mm * P * dj
    )
    pos = S + f * q * (1 - q) * P / (L * D1) * j * T
    return vol * pos / 2, norm, M([list(Y) for Y in [Wr, Wq, Wu, Wv]])


def witness(h, s, l, u, v, z, e, x, t, p, q):
    """Simplified signed frame. Check both strict factors separately."""
    f = 1 - h
    y = h / f
    a = f * p / (1 - h * p)
    b = f * q / (1 - h * q)
    d = 1 - b
    r = p * (1 - q) / (q * (1 - p))
    al = (1 - x) * r * t
    be = x * t
    tau = 1 - al - be
    L = l * (1 - x) / (1 - be)
    mm = L * be
    rho = d + b / L
    D1 = 1 - e * rho
    P = 1 - e * d
    A = l * x * u + (1 - l) * z
    B = l * (1 - x) * v + (1 - l) * (1 - z)
    C = 1 - A - B
    J0 = A * (1 - u * be - v * (1 - be)) - C * be * u
    D = (1 - e) * u * C - e * b * ((1 - t) / ((1 - x) * t)) * (1 - u) * A
    E = P * (1 - be) * v - e * b * B / L
    W = (1 - s) + s * B
    R = D1 * A * C - e * (1 - e) * d * J0
    shape = (1 - s * y * P) * D * E + b / (d * mm) * (B + y * P * W) * (
        D1 * (1 + s * y * P) * A * C - e * (1 - e) * d * J0
    )
    C0 = (
        (1 - e) * u * C * (1 - be) * v
        + b
        * (1 - t)
        / ((1 - x) * t)
        * (1 - u)
        * A
        * ((L - e * b) * B / (d * L) - e * (1 - be) * v)
        + b * B * A * (L - e) * (1 - u * be - v * (1 - be)) / (d * mm)
    )
    assert L > e > 0 and R > 0 and J0 > 0 and C0 > 0
    assert shape / P == (1 - s * y * P) * C0 + b * y / (d * mm) * (
        (W + s * B) * R + s * D1 * A * C * (B + y * P * W)
    )
    num = (1 - a) * d**3 * (1 - l) * t * J0 / (2 * b * (1 - be) * D1**4)
    sq = r * x * (1 - x) * tau / D1
    return num, sq, shape / P, a, b, y


def test(args):
    J = weights(*[Jet(x, [int(i == j) for j in range(11)]) for i, x in enumerate(args)])
    det = M([[1] + [x / z.x for x in z.d] for z in J]).det()
    t = [z.x for z in J]
    assert min(t) > 0
    C = link_star.incidence(tuple(tri.diags(T)), 4)
    L = C.transpose() * link_star.weighted(C, t)
    L1 = M([row[3:] for row in L.tolist()[3:]])
    Y = L1.inv() * M([[-row[0], -row[1]] for row in L.tolist()[3:]])
    F, S, V = beta(*args)
    assert Y == V
    U = L1.det()
    f = link_star.full(T, 3, t) * prod(t[:-1]) * abs(det)
    N, sq, G, a, b, y = witness(*args)
    s = args[1]
    Z = N * s * G / (1 + y) ** 3 / (1 + a * y) / (1 + b * y)
    assert (F > 0) == (f > 0) == (Z > 0)
    assert F**2 * S == f**2 / U**5 == Z**2 * sq * s / y
    return int(F > 0)


def beta_rule(P, D, m):
    """Integrate P(y)/prod(1+d*y)^m against dy/(pi sqrt(y))."""
    v = Q(0)
    x = Pol([0, 1])
    den = prod((1 + d * x) ** m for d in D)
    check = Pol([])
    for d in D:
        z = (x - 1) / d
        g = den(z) // x**m
        num = P(z)
        coeff = []
        for i in range(m):
            c = (num[i] - sum(g[i - j] * w for j, w in enumerate(coeff))) / g[0]
            coeff.append(c)
            n = m - i - 1
            check += c * (den // (1 + d * x) ** (m - i))
            v += c * Q(comb(2 * n, n), 4**n) / Q(isqrt(int(d.p)), isqrt(int(d.q)))
    assert P == check
    return v


def control(a, b, l, u, v, z, e, x, t):
    """Fixed (a,b,lambda,u,v,z,eta,x,t) controls for both weights."""

    def value(y, s, k):
        h = y / (1 + y)
        p = a * (1 + y) / (1 + a * y)
        q = b * (1 + y) / (1 + b * y)
        args = (h, s, l, u, v, z, e, x, t, p, q)
        _, _, Y = beta(*args)
        N, sq, F, *_ = witness(*args)
        if k == 0:
            return N * F
        A = [[1, 0], [0, 1], [0, 0]] + Y.tolist()

        def area(i, j, k):
            u, v = A[i]
            s, t = A[j]
            x, z = A[k]
            return (s - u) * (z - v) - (t - v) * (x - u)

        return (
            N
            * F
            * sum(area(*f) ** 2 for f in T)
            * ((1 + y) * (1 + a * y) * (1 + b * y)) ** 2
        )

    total = []
    for k in (0, 1):
        ys = [Q(i) for i in range(1, 4 + 6 * k)]
        ss = [Q(i, 7) for i in range(1, 4 + 2 * k)]

        def interpolate(X):
            return M([[v**i for i in range(len(X))] for v in X]).inv()

        P = (
            interpolate(ys)
            * M([[value(y, s, k) for s in ss] for y in ys])
            * interpolate(ss).transpose()
        )
        assert Q(1, 3) not in ss
        test = (
            M([[Q(2, 3) ** j for j in range(len(ys))]])
            * P
            * M([[Q(1, 3) ** i] for i in range(len(ss))])
        )
        assert test[0, 0] == value(Q(2, 3), Q(1, 3), k)
        W = Pol((P * M([[Q(2, 5 + 2 * i)] for i in range(len(ss))])).entries())
        total.append(str(beta_rule(W, [Q(1), a, b], 3 + 2 * k)))
    h = Q(1, 2)
    p = 2 * a / (1 + a)
    q = 2 * b / (1 + b)
    return [str(witness(h, h, l, u, v, z, e, x, t, p, q)[1])] + total


def placements():
    """Classify single separators by the components left after deleting them."""
    from itertools import combinations, permutations

    rows = {"13": [], "31": []}
    outer = (0, 1, 2)
    target = {tuple(sorted(f)) for f in T}
    for i, disk in enumerate(tri.tri(4)):
        E = tri.diags(disk)
        graph = set(E) | set(combinations(outer, 2))
        faces = {tuple(sorted(f)) for f in (*disk, outer)}
        sep = [
            f
            for f in combinations(range(7), 3)
            if f not in faces and all(e in graph for e in combinations(f, 2))
        ]
        if len(sep) != 1:
            continue
        remaining = set(range(7)) - set(sep[0])
        outside = remaining & set(outer)
        while True:
            new = {x for e in graph if set(e) & outside for x in e} & remaining
            if new <= outside:
                break
            outside |= new
        inner = remaining - outside
        assert len(inner) in (1, 3)
        for m in sorted(inner):
            if len(inner) == 3:
                rows["13"].append([i, m])
            else:
                e = sum(m in edge and edge[0] < 3 for edge in E)
                rows["31"].append([i, m, e])
                if e == 1:
                    assert any(
                        f[m] == 3
                        and {tuple(sorted(f[v] for v in face)) for face in disk}
                        == target
                        for a in permutations(outer)
                        for b in permutations(range(3, 7))
                        for f in [a + b]
                    )
    assert list(map(len, rows.values())) == [9, 7]
    return rows


def run():
    counts = [0, 0]
    for j in range(40):
        h, s, l, u, v, z, e, x, t, p, q = [
            Q((37 * i + 17 * j) % 97 + 1, 99) for i in range(11)
        ]
        r = p * (1 - q) / (q * (1 - p))
        t /= max(1, r)
        tau = 1 - (x + r * (1 - x)) * t
        e *= l * (1 - x) * (1 - r * t) / tau
        counts[test((h, s, l, u, v, z, e, x, t, p, q))] += 1
    counts[test([Q(i, 100) for i in [99, 99, 95, 95, 95, 50, 10, 45, 70, 1, 7]])] += 1
    h = Q(1, 2)
    controls = [
        control(a, b, h, h, h, h, Q(1, 8), h, t)
        for a, b, t in [(Q(1, 4), Q(4, 9), h), (Q(4, 9), Q(1, 4), Q(1, 4))]
    ]
    print(
        json.dumps(
            {
                "outer_first": placements(),
                "negative_positive": counts,
                "ratio_bare_S2": controls,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    run()
