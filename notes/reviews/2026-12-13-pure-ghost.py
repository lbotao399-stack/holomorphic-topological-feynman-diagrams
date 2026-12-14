"""Independent intercept signs and ordinary moments for the neutral two-loop map."""

from fractions import Fraction as F
from hashlib import sha256
from math import comb
from itertools import combinations
import json
import sympy as S


def coefficients():
    x, z, a, w, u, v = S.symbols("x z a w u v")

    # The total momentum has been absorbed by shifting x,z down by T/2.
    def difference(h):
        return S.expand(h.subs({x: x + a, z: z + a}) + h - h.subs(x, x + a) - h.subs(z, z + a))

    def mixed(k):
        return S.expand(
            u * (k.subs({x: x + a, w: w + v * a}) - k.subs(x, x + a))
            + v * (k.subs(w, w - u * a) - k)
        )

    def ref(f):
        return S.expand(f - f.subs(x, -x - a))

    def shift(f):
        return f.subs(x, x + a) - f

    for n in range(1, 20, 2):
        J = x**n
        H = (x**2 * z**n - z**2 * x**n) / 2
        beta = a * (x + a / 2) * shift(J)
        f = beta - a * (x + z + a) * shift(J)
        assert S.expand(difference(H) - f + f.xreplace({x: z, z: x})) == 0
        K = -J * w**2 / (2 * u * v)
        G = S.expand(mixed(K) + w * a * shift(J))
        assert S.expand(G + a**2 * (v * (x + a) ** n + u * x**n) / 2) == 0
        assert S.expand(ref(G) - (u + v) * beta + (u + v) * a * shift(x * J)) == 0
        R = x ** (n + 1)
        B = a * shift(R)
        assert S.expand(difference(z * R - x * R.subs(x, z)) - B + B.subs(x, z)) == 0
        assert S.expand(mixed(w * R) - u * v * B) == 0
    eta = w - (u + v) * x / 2
    for n in range(10):
        assert S.expand(mixed(eta**n).coeff(a, 2)) == 0
        assert (
            S.expand(
                mixed(eta**n).coeff(a, 3)
                - comb(n, 3) * u * v * (v * v - u * u) * eta ** (n - 3) / 4
            )
            == 0
        )
    k = mixed(eta**4)
    h = u * v * (v * v - u * u)
    assert S.expand(k - h * a**3 * (eta - u * a / 2)) == 0
    assert S.expand(ref(k) + h * a**3 * (u + v) * (x + a / 2)) == 0
    flags = [2, 0, 4, 3, 8, 1, 5, 9]
    inversions = sum(i > j for i, j in combinations(flags, 2))
    assert inversions == 7
    return dict(
        centered_J_powers=list(range(1, 20, 2)),
        mixed_quartic=str(S.factor(k)),
        fan_inversions=inversions,
    )


def moments(limit):
    hash = sha256()
    count = 0
    # V=1-S, r the path fraction, T=t V with independent uniform t.
    r = V = F(1)
    for n in range(limit + 1):
        if n:
            r *= F(2 * n + 1, 2 * n + 2)
            V *= F(2 * n + 2, 2 * n + 3)
        assert r * V == F(3, 2 * n + 3)
        # h=s S+T with S,T,1-S-T Dirichlet (1/2,1,1).
        val = F(0)
        j_moment = F(3 * 2**n, 1)
        for j in range(n):
            j_moment *= F(j + 1, 2 * j + 5)
        j_moment /= 3
        for j in range(n + 1):
            if j:
                j_moment *= F(2 * j - 1, 2 * (n - j + 1))
            val += comb(n, j) * j_moment / (j + 1)
        # Integral of the symmetric tadpole density via a beta recurrence.
        beta = F(2, 3)
        for j in range(1, n + 1):
            beta *= F(2 * j, 2 * j + 3)
        assert val == 3 * (F(2, 2 * n + 3) + beta - F(1, n + 1))
        leading = 3 * (F(1, n + 1) - F(4, 2 * n + 3) + F(1, n + 2))
        # Coefficient of b^j c^(n+1-j) before any ghost polynomial is chosen.
        for j in range(n + 2):
            left = F(comb(n, j - 1), j * (j + 1) * (n - j + 2)) if j else 0
            right = F(comb(n, j), (n - j + 1) * (n - j + 2) * (j + 1)) if j <= n else 0
            value = r * V * (left - right)
            assert value == leading * (int(j == n + 1) - int(j == 0))
            count += 1
        hash.update(f"{n} {val} {leading}\n".encode())
    return dict(
        maximum_power=limit,
        fan_coefficients=count,
        cycle_moments=limit + 1,
        sha256=hash.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(dict(intercept=coefficients(), moments=moments(128)), indent=2))
