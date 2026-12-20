"""Maxwell uplift on the smooth massive CP3 branch. All checks are exact."""

from itertools import combinations

from sympy import I, expand, symbols

from vector import background


def radial():
    F, y, z, bar, _, _, s, R, _, D, C, b2, P, w1, w2, V, a, b, d, G, H, J, K = (
        background()
    )
    mu = (1 - y * y) * R
    # R_0 and R_2/i for k = 2 partial_a.
    r = y * (z - 1 / b2)
    u = r / z
    t = z * y * y - 1  # t here is b times the orthonormal sphere coefficient
    r1 = w1 * t / 4
    r2 = -w2 * t / 4
    r3 = -r
    assert u.diff(y) - d / z == 1
    assert d == -(y / b2).diff(y)

    x1 = r1 - a * u
    x2 = r2 - b * u
    x3 = r3 - d * u
    assert x1 + x2 == -y * (1 - s) / (z * b2)
    assert x1.diff(y) - x3 / 2 == -(z * H + a * d / z)
    assert x2.diff(y) + x3 / 2 == -(z * J + b * d / z)
    for pole, collapse, w in [(1, r2, w2), (-1, r1, w1)]:
        assert not collapse.subs(y, pole)
        assert not (4 * collapse / w - r3).subs(y, pole)
    M12 = V * r3 - (a * x2 + b * x1) / z + z * u * G
    M13 = w1 / w2 * r2 - (a * x3 + d * x1) / z + z * u * H
    M23 = w2 / w1 * r1 - (b * x3 + d * x2) / z + z * u * J
    T = K + a * J + b * H + d * G + 2 * a * b * d / z**2
    assert M12.diff(y) + (M13 - M23) / 2 == T
    flux = P / (4 * b2)
    rhs = z * (u * K + r1 * J + r2 * H + r3 * G) - z * z * V * u
    rhs += V * r3 * d + w1 / w2 * r2 * b + w2 / w1 * r1 * a
    assert flux.diff(y) == rhs
    print("Rotation, two polar tests, Page Bianchi and external NS equations passed")

    # E*b = mu/(4V), E*|k|^2 = flux/V. These imply all the local
    # stress identities checked independently below with abstract r,t.
    assert -C * mu / 4 == flux
    assert t * t / b2 - r * r == flux / V
    assert t * bar(t) / b2 + r * bar(r) == mu * (2 + C) / (4 * V)
    assert -C * mu / 4 + flux + 2 * V * (t * bar(t) / b2 + r * bar(r)) == mu
    print("RR squares, pointwise graviphoton norm and Einstein normalization passed")

    # Complex mixed stresses. Use the conventions of vector.py and
    # flavour.py. A vanishing complex coefficient kills both real tensors.
    A = (1 - s) / (1 + z)
    X = A * y * (z / R + 3 / D)
    U = 2 * A / R
    other = [z * U, 1 + X + a * U, 1 - X + b * U, 2 * X.diff(y) + d * U]

    def mixed(v):
        return sum(
            weight * component * bar(value)
            for weight, component, value in zip(
                [V, w2 / w1, w1 / w2, V], [r, r1, r2, r3], v
            )
        )

    assert not mixed(other) + flux * bar(U.diff(y))
    for i in range(3):
        h, x, ell = [F(int(i == j)) for j in range(3)]
        moment = y * (z + 1 / b2) / 2
        B = w1 * (1 + y * y * z) / 8
        f0 = a * h + z * x
        f2 = B * h - moment * x - z * G * h + b * x
        f3 = f0 + moment * (h + 2 * ell)
        f1 = w1 / w2 * f2 + B * (h + 2 * ell)
        assert not -C * mu * h / 8 + mixed([f0, f1, f2, f3]) + flux * ell
    print("Mixed R with relative and flavour stresses vanish before integration")


# Orthonormal exterior algebra, slot zero timelike, orientation 0 ... 9.
# Tuple entries label wedge factors in ascending order.
def sign(k):
    return -1 if 0 in k else 1


def scale(a, u):
    return {k: a * v for k, v in u.items()}


def add(*terms):
    out = {}
    for u in terms:
        for k, v in u.items():
            out[k] = out.get(k, 0) + v
    return {k: expand(v) for k, v in out.items() if expand(v) != 0}


def parity(k, j):
    return (-1) ** sum(x > y for x in k for y in j)


def wedge(u, v):
    terms = []
    for k, a in u.items():
        for j, b in v.items():
            if set(k).isdisjoint(j):
                terms.append({tuple(sorted(k + j)): parity(k, j) * a * b})
    return add(*terms)


def star(u, n=10):
    out = {}
    for k, a in u.items():
        j = tuple(x for x in range(n) if x not in k)
        out[j] = sign(k) * parity(k, j) * a
    return out


def contract(i, u):
    return {
        k[: k.index(i)] + k[k.index(i) + 1 :]: (-1) ** k.index(i) * a
        for k, a in u.items()
        if i in k
    }


def inner(u, v):
    return sum(sign(k) * a * v.get(k, 0) for k, a in u.items())


def degree(u, n):
    return {k: a for k, a in u.items() if len(k) == n}


def quadratic():
    # The common warp on f is stripped off. The 89 area is Z, so
    # dy = |k| e^8 and k = -|k| e_9. Strip |k| in the Bianchi and
    # |k|^2 in the two quadratic NS factors.
    r1, r2, t1, t2 = symbols("r1 r2 t1 t2", real=True)
    r, t = r1 + I * r2, t1 + I * t2
    J1, J2, Z = {(4, 5): 1}, {(6, 7): 1}, {(8, 9): 1}
    B = add({(): r}, scale(I * t, J1), scale(-I * t, J2), scale(r, wedge(J1, J2)))
    R = wedge(B, add({(): 1}, scale(-I, Z)))
    dy = {(8,): 1}
    assert not add(scale(-1, contract(9, R)), scale(I, wedge(dy, R)))
    f = dict(zip(combinations(range(4), 2), symbols("f0:6", real=True)))
    dual = star(f, 4)
    assert not add(star(dual, 4), f)
    complex_rr = wedge(add(f, scale(-I, dual)), R)
    rr = {k: v.as_real_imag()[0] for k, v in complex_rr.items()}
    rr = add(rr)
    ns = scale(-1, wedge(dual, dy))
    lam = {k: (-1) ** (len(k) // 2) * v for k, v in rr.items()}
    assert not add(star(lam), scale(-1, rr))
    assert not add(scale(-1, wedge(f, contract(9, rr))), scale(-1, wedge(ns, rr)))
    assert expand(inner(ns, ns) + inner(f, f)) == 0
    assert expand(inner(rr, rr)) == 0
    print(
        "All six Maxwell components: 10D duality, quadratic Bianchi and dilaton passed"
    )

    # Preserve both f wedge f and f wedge star(f). The only background
    # relation needed is Im(t^2-r^2)=0. The real part equals E |k|^2.
    real, imag = expand(t * t - r * r).as_real_imag()
    size = r1 * r1 + r2 * r2 + t1 * t1 + t2 * t2
    ns_rr = add(
        *(wedge(degree(rr, k - 2), star(degree(rr, k))) for k in (2, 4, 6, 8, 10))
    )
    angular = wedge(J1, J2)
    expected = wedge(
        add(scale(-real, wedge(f, f)), scale(-imag, wedge(f, dual))), angular
    )
    assert not add(ns_rr, scale(-2, expected))
    ns_left = scale(-1, wedge(f, contract(9, star(ns))))
    assert not add(ns_left, wedge(wedge(f, f), angular))
    print("Internal NS equation holds including the pseudoscalar Maxwell invariant")

    def stress(u, i, j):
        return inner(contract(i, u), contract(j, u))

    trace = inner(f, f)
    pseudo = inner(f, dual)
    for i in range(10):
        for j in range(i, 10):
            rr_tensor = stress(rr, i, j)
            if j < 4:
                pair = stress(f, i, j) + stress(dual, i, j)
                assert expand(stress(ns, i, j) - stress(dual, i, j)) == 0
                assert expand(rr_tensor - 2 * size * pair) == 0
            elif i < 4:
                assert not expand(rr_tensor) and not expand(stress(ns, i, j))
            else:
                assert not expand(
                    rr_tensor
                    - 2 * int(i == j and i >= 8) * (real * trace + imag * pseudo)
                )
                assert not expand(stress(ns, i, j) + int(i == j == 8) * trace)
    print("All 55 Einstein components passed before setting Im(t^2-r^2) to zero")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    radial()
    quadratic()
