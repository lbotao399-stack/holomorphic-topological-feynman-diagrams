"""Rational bounds and beta product checks on two-side marked chains."""

from fixed_marked import terminal, bare
import json
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as M
from math import factorial as fact, comb as C, prod
from functools import cache


@cache
def G(k):
    """Gamma(k/2) with powers of sqrt(pi) suppressed."""
    assert k > 0
    if k % 2:
        i = k // 2
        return Q(fact(2 * i), fact(i) * 4**i)
    return Q(fact(k // 2 - 1))


@cache
def B(a, b, x, y):
    return (G(a + x) * G(b + y) * G(a + b)) / (G(a) * G(b) * G(a + b + x + y))


def table(n):
    """Recursive moments. The last exponent, on Z, is always doubled."""

    @cache
    def f(i, r, b, m):
        if i == 1:
            return Q(0) if b else B(2 * n, 4, 0, 2 * r) / (r + 1)
        a = 2 * n - i + 1
        return Q(a * (a + 2), (a + 2 * b + 2 * r) * (a + 2 * b + 2 * r + 2)) * h(
            i, r, b, m
        ) + (Q(2 * r, a + 2 * b + 2 * r + 2) * f(i, r - 1, b, m) if r else Q(0))

    def h(i, l, b, m):
        return sum(
            C(b, j) * B(i - 1, 5, m, 2 * j) * g(i - 1, l + j, j, b - j, m + 2 * j)
            for j in range(b + 1)
        )

    def g(i, l, j, b, m):
        if j:
            return sum((-1) ** k * C(j, k) * f(i, l + k, b, m) for k in range(j + 1))
        return f(i, l, b, m)

    def moment(r, b, m):
        return sum(C(b, j) * f(n, r + j, b - j, m + 2 * j) for j in range(b + 1))

    def clear():
        f.cache_clear()

    return moment, clear


def fac(c, t):
    return P([1, -1 / c]) ** t


def interp(m, N, a):
    k = (m + 1) // 2

    x = P([0, 1])
    one = P([1])

    assert 0 < min(a) < max(a) < 1 and len(set(a)) == N
    z = [r * r for r in a]
    R = prod(fac(v, 2) for v in z)
    T = P([1])
    for j in range(1, k):
        T[j] = -sum(R[i] * T[j - i] for i in range(1, j + 1))
    err = T * R
    if m % 2 == 0:
        pol = (one - err) // (x**k)
    else:
        pol = P([])
        for u, v in zip(a, z):
            y = x - v
            h = R // (y * y)
            pol += (
                u ** (-m)
                * (h / h(v))
                * (one - y * (h.derivative()(v) / h(v) + Q(m, 2) / v))
            )
    assert all(pol(v) * u**m == 1 for u, v in zip(a, z))
    assert all(2 * v * pol.derivative()(v) + m * pol(v) == 0 for v in z)
    return pol, err


def nodes(c, N):
    poly = P(
        list(
            M([[c[i + j] for i in range(N)] for j in range(N)]).solve(
                M([[-c[i + N]] for i in range(N)])
            )
        )
        + [1]
    )
    points = []
    den = 512
    a = Q(0)
    for j in range(1, den + 1):
        b = Q(j, den)
        if poly(a * a) * poly(b * b) < 0:
            lo, hi = a, b
            for _ in range(9):
                mid = (lo + hi) / 2
                if poly(lo * lo) * poly(mid * mid) < 0:
                    hi = mid
                else:
                    lo = mid
            points.append((lo + hi) / 2)
        a = b
    assert len(points) == N
    return tuple(points)


def pi_bounds():
    # pi/4 = atan(1/2)+atan(1/3)
    def trunc(n):
        return sum(
            Q(4 * (-1) ** i, (2 * i + 1) * j ** (2 * i + 1))
            for i in range(n)
            for j in (2, 3)
        )

    return trunc(32), trunc(33)


def integral_mass(n):
    def beta(a, b):
        return G(a) * G(b) / G(a + b)

    # sqrt(pi) exponent cancels the original n copies
    e = n % 2 + sum(i % 2 + 1 - (i + 5) % 2 for i in range(1, n))
    assert e == n
    v = (
        G(n)
        * prod(beta(2 * n - i + 1, 4) for i in range(1, n + 1))
        * prod(beta(i, 5) for i in range(1, n))
    )
    assert v == Q(str(bare(n)))
    return v


def bracket(L, U, digits):
    k = 10**digits
    assert 0 < L < U
    return [int((L * k).floor()), int((U * k).ceil())]


def check_direct(n):
    # Construct a rational interior position and compare original transfers.
    r = [Q(2 * i + 3, 3 + i) for i in range(n)]
    D = [Q(3 * n + 1 - 2 * i, n + 1) for i in range(n)] + [Q(0)]
    E = [Q(2 * n - i, n + 2) for i in range(n)] + [Q(0)]
    R = sum(r)
    u = [sum(r[: i + 1]) / R for i in range(n)]
    y = sum(a * b for a, b in zip(r, D))
    x = 1 / (1 + y + sum(a * b for a, b in zip(r, E)))
    v = [x * R * u[i] * (D[i] - D[i + 1] + E[i] - E[i + 1]) for i in range(n)]
    V = [x + sum(v[:i]) for i in range(n + 1)]
    assert V[-1] == 1
    T = [V[i + 1] * (1 / u[i] - 1 / u[i + 1]) for i in range(n - 1)]
    Z = Q(1)
    W = H = Q(0)
    for i in range(n):
        p = V[i] / V[i + 1]
        w = (D[i] - D[i + 1]) / (D[i] - D[i + 1] + E[i] - E[i + 1])
        W = p * W + (1 - p) * w
        H *= p
        if i < n - 1:
            z = (1 + sum(T[i + 1 :])) / (1 + sum(T[i:]))
            H += Z * (1 - z) * W * (1 - W)
            Z *= z
    assert W == x * y
    rho = Z * W**2 / (Z * W + H)
    assert rho == 1 / (
        1 + R * (D[0] + sum(a * b * c for a, b, c in zip(r, D, E))) / y**2
    )
    return str(rho)


def run(n, J, N):
    p = 6 - n
    a = Q(p, 2)
    c = Q(n, 2)
    b = n + Q(p + 3, 2)
    w = G(int(2 * b + 2)) * G(6) / (G(int(2 * a + 2 * b + 2)) * G(n))
    f, clear = table(n)
    pi0, pi1 = pi_bounds()
    low_pi, high_pi = (pi0, pi1) if p % 2 else (Q(1), Q(1))
    L = U = W = Q(0)
    rows = []
    previous = Q(1)
    for j in range(J):
        m = p + 2 * j
        k = (m + 1) // 2
        pts = nodes([f(m // 2, i + k, 0) for i in range(2 * N)], N)
        pol, err = interp(m, N, pts)
        z = sum(q * f(m, i, m) for i, q in enumerate(pol))
        e = sum(q * f(m // 2, i, 0) for i, q in enumerate(err))
        u = min(z + e, f(m // 2, 0, 0), previous)
        l = max(z, f(k, 0, 2 * k))
        assert 0 < l <= u and e > 0
        L += l * w
        U += u * w
        W += w
        previous = u
        rows.append(bracket(l, u, 9))
        w *= ((a + j) * (a + c + Q(5, 2) + j)) / (
            (2 * a + 2 * c + Q(5, 2) + j) * (1 + j)
        )
    # The tail uses the monotonicity of the moments.
    assert 0 < W < low_pi
    L = L / high_pi
    U = U / low_pi + (1 - W / high_pi) * previous
    clear()
    factor = Q(str(terminal(p, n))) * integral_mass(n)
    result = dict(
        p=p,
        n=n,
        rho_control=check_direct(n),
        moments_1e9=rows,
        normalized_1e9=bracket(L, U, 9),
        factor=str(factor),
        mass_1e20=bracket(L * factor, U * factor, 20),
    )
    L *= factor
    U *= factor
    if n == 2:

        def exact(pi):
            return -Q(14561, 943977434400000) + pi * pi / 590413824000

        assert L < exact(pi0) < exact(pi1) < U
        L, U = exact(pi0), exact(pi1)
        result["closed_1e20"] = bracket(L, U, 20)
    return result, L, U


def verify():
    for n in range(1, 65):
        integral_mass(n)
    J, N = 7, 12
    out = dict(mass_checks=64, weights=J, hermite_nodes=N, turns=[])
    L = U = 3 * integral_mass(6)
    for n in range(2, 6):
        row, a, b = run(n, J, N)
        out["turns"].append(row)
        L += 6 * a
        U += 6 * b
    out["absolute_27_1e20"] = bracket(L, U, 20)
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
