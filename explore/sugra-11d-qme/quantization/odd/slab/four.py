"""Exact colour and restriction checks for the fourth interval order."""

from fractions import Fraction as F
from math import comb


def exceptional():
    # Compute Hessian contractions on the E8 x E8 adjoint.  In an
    # orthonormal frame the metric difference is m=diag(1,-1).  Work
    # with real representatives u±v in each summand, and put the
    # imaginary scalar back into the second summand by its powers.
    n = 248

    # Sparse arithmetic for x=(u,iu), y=(v,iv). Decode the two test
    # labels and the factor number of a basis vector separately.
    def pair(a, b):
        return int(a == b)

    def M(a, b):
        return pair(a, b) * (1 - 2 * (a // n))

    def hessian(a, b, j, k):
        # x_a,x_b use two orthogonal directions in each summand.
        # Return (real,imaginary) times 48. The ambient B-pair of the
        # test vectors is zero, their M-pair is 2 delta_ab.
        real = 6 * pair(a, b) * M(j, k)
        imaginary = 0
        for c, d in ((a, b), (b, a)):
            if j % n == c and k % n == d:
                l = j // n + k // n
                w = 1 + 3 * (-1) ** l
                if l == 0:
                    real += w
                if l == 1:
                    imaginary += w
                if l == 2:
                    real -= w
        return real, imaginary

    def trace(a, b, c, d):
        real = imaginary = 0
        active = {0, 1, n, n + 1}
        probes = {(j, j) for j in range(2 * n)} | {
            (j, k) for j in active for k in active
        }
        for j, k in probes:
            x, y = hessian(a, b, j, k)
            z, w = hessian(c, d, j, k)
            real += x * z - y * w
            imaginary += x * w + y * z
        assert not imaginary
        return F(real, 48**2)

    u = trace(0, 0, 0, 0)
    v = trace(0, 0, 1, 1)
    w = trace(0, 1, 0, 1)
    assert u == F(63, 8) and v == F(47, 6) and w == F(1, 48)
    assert u / F(3, 4) == F(21, 2)
    print("E8 squared contraction ratio", u / F(3, 4))
    print("E8 mixed contractions", v, w, "difference", v - w)
    # Norm of the symmetric polarisation of (s^2 - st + t^2)/4.
    return (2 * F(n * (n + 2), 3) + F(n * n, 6)) / 16


def orthogonal():
    # Symmetric polynomials of four coordinate entries, with each
    # coordinate denoting one of the two summation eigenvalues.
    # Coefficients for the distinct-index trace in the fourth power.
    c = [1, -1, 1]
    square = [
        sum(c[i] * c[j] for i in range(3) for j in range(3) if i + j == a)
        for a in range(5)
    ]
    assert square == [1, -2, 3, -2, 1]
    n = 32
    ratio = F(n * (square[0] + square[4]) - sum(square), 18)
    trace_pair = F(square[2], 18)
    assert ratio == F(7, 2) and trace_pair == F(1, 6)
    print("Orthogonal squared contraction ratio", ratio)
    # Distinct roots for x and y on disjoint four-planes.
    # The skew basis has trace square -2.
    edges = comb(n, 2)
    adjacent = n * comb(n - 1, 2)
    squares = 3 * comb(n, 4)
    return (4 * edges + 6 * adjacent * F(2, 3) ** 2 + 24 * squares * F(1, 3) ** 2) / 16


def main():
    assert __debug__
    so16 = (16 - 2) * 2
    spin = 4 * sum(comb(3, k - 1) for k in range(1, 5))
    assert so16 + spin == 60
    print("Trace index", so16, spin, (so16 + spin) // 30)
    assert all(2 * n == m + w - 1 for n, m, w in ((4, 7, 2), (4, 9, 0)))
    a, b = exceptional(), orthogonal()
    assert (a, b, b - a) == (3224, 20584, 17360)
    print("Quartic norms", a, b, "difference", b - a)


if __name__ == "__main__":
    main()
