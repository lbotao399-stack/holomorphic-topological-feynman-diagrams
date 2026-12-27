"""Exact polynomial differential operators for the strict planar commutator closure."""

from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial, perm


class Op(Counter):
    """Key w,z,d_w,d_z powers followed by sd power. Derivatives act to the right."""

    def __add__(self, other):
        out = Op(self)
        out.update(other)
        return Op({key: v for key, v in out.items() if v})

    # The default Counter in-place sum drops negative entries.
    __iadd__ = __add__

    def __rmul__(self, value):
        return Op({key: value * v for key, v in self.items() if value and v})

    def __sub__(self, other):
        return self + (-1) * other

    def __mul__(self, other):
        out = Op()
        for (i, j, r, s, t), v in self.items():
            for (k, ell, p, q, u), y in other.items():
                for c in range(min(r, k) + 1):
                    for d in range(min(s, ell) + 1):
                        key = (i + k - c, j + ell - d, r + p - c, s + q - d, t + u)
                        out[key] += (
                            v * y * comb(r, c) * perm(k, c) * comb(s, d) * perm(ell, d)
                        )
        return Op({key: v for key, v in out.items() if v})

    def transpose(self):
        out = Op()
        for (i, j, r, s, t), v in self.items():
            out += (-1) ** (r + s) * v * term(0, 0, r, s, t) * term(i, j, 0, 0)
        return out

    def check(self):
        assert self.transpose() == (-1) * self
        assert all(r + s for _, _, r, s, _ in self)


def term(i, j, r, s, t=0):
    return Op({(i, j, r, s, t): Q(1)})


def comm(f, g):
    return f * g - g * f


def moyal(i, j):
    """The Hamiltonian w^i z^j with Moyal multiplier c_k=6^k d^k/(2k+1)!."""
    out = Op()
    for n in range(1, i + j + 1, 2):
        k = (n - 1) // 2
        for h in range(max(0, n - i), min(j, n) + 1):
            out += Q(
                6**k * (-1) ** h * comb(n, h) * perm(i, n - h) * perm(j, h),
                factorial(n),
            ) * term(i - n + h, j - h, h, n - h, k)
    out.check()
    return out


E = term(1, 0, 1, 0) + term(0, 1, 0, 1)
one = term(0, 0, 0, 0)
cubic = [moyal(3 - i, i) for i in range(4)]


def A(r, j):
    out = Op()
    if j < r + 1:
        out += Q((-1) ** j * (r + 1 - j), r + 1) * term(1, 0, j, r - j)
    if j:
        out += Q((-1) ** (j - 1) * j, r + 1) * term(0, 1, j - 1, r + 1 - j)
    return out


def B(r, j):
    return (-1) ** j * (E + Q(r + 1, 2) * one) * term(0, 0, j, r - 1 - j)


def descent(r):
    power = term(0, 0, 0, r)
    assert comm(cubic[1], power) == (-2 * r) * A(r, 0)
    assert comm(cubic[2], power) == (-4 * r) * A(r, 1) - Q(2 * r * (r - 1), r + 1) * B(
        r, 0
    )
    for kind, k in ((A, r + 1), (B, r - 1)):
        for j in range(k + 1):
            x = kind(r, j)
            x.check()
            if j:
                assert comm(moyal(2, 0), x) == (2 * j) * kind(r, j - 1)
            if j < k:
                assert comm(moyal(0, 2), x) == (-2 * (k - j)) * kind(r, j + 1)
    p = term(0, 0, 0, r - 2)
    e = E * (E + r * one) * p

    def lower(kind, k):
        v = Op()
        for i in range(k + 1):
            v += ((-1) ** i * comb(k, i)) * comm(cubic[i], kind(r, k - i))
        v.check()
        return v

    x, y = lower(A, 3), lower(B, 2)
    assert x == Q(-3 * (r + 2), r + 1) * e
    assert y == -(2 * r + 3) * e - Q(r * (r + 1) ** 2, 2) * p
    assert y - Q((r + 1) * (2 * r + 3), 3 * (r + 2)) * x == -Q(r * (r + 1) ** 2, 2) * p
    assert comm(term(0, 0, 1, r - 1), moyal(4, 0)) + 4 * comm(
        cubic[0], B(r, 0)
    ) == 96 * term(0, 0, 0, r + 2, 1)
    for a in (3, 7):
        value = comm(term(0, 0, a, 0), comm(term(0, 0, r, 0), cubic[0]))
        assert value == 6 * a * r * term(0, 0, r + a - 2, 1)
        assert comm(moyal(0, 2), value) == 12 * a * r * term(0, 0, r + a - 1, 0)
    print("order", r, "lowering", -Q(r * (r + 1) ** 2, 2), "raising", 96, 42 * r)


def check_symbols(m, r):
    """Normal ordering all coefficients, including lower degrees at higher powers of sd."""
    first = Q(1, m + 2) * comm(moyal(m + 2, 0), term(0, 0, r, 0))
    second = Q(1, m + 1) * comm(moyal(m + 1, 0), term(0, 1, r, 0)) if m >= r else None
    for op in [first] + ([second] if second is not None else []):
        op.check()
        for i, j, h, l, k in op:
            assert i + j <= m - 2 * k and h + l <= r + 2 * k
    top = Op({key: v for key, v in first.items() if key[0] + key[1] == m})
    assert top == (-r * (m + 1)) * term(m, 0, r - 1, 1)
    for j in range(min(m, r - 1) + 1):
        assert perm(m, j) * perm(r - 1, j) > 0
    if second is not None:
        top = Op({key: v for key, v in second.items() if key[0] + key[1] == m})
        assert top == term(m, 0, r, 0) - m * r * term(m - 1, 1, r - 1, 1)
        trace = sum(
            v * factorial(r) * perm(i, h) * perm(j, l)
            for (i, j, h, l, _), v in top.items()
        )
        assert trace == factorial(r) * (1 - r) * perm(m, r) != 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for r in range(3, 26, 2):
        descent(r)
    for m in range(17):
        for r in range(3, 18, 2):
            check_symbols(m, r)
    print("principal symbols and full transpose checks", 17 * 8)
    alpha = Q(323 * factorial(7), 675675)
    val = alpha
    for j in range(1, 5):
        order = 6 * j + 1
        print(2 * j, "loops", "degree", order, "coefficient", val)
        val *= 84 * order * alpha
