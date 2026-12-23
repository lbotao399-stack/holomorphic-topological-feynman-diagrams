"""First variations of the overlap rows in mixed-trace-next.md."""

from collections import defaultdict
from math import comb
from pathlib import Path
from runpy import run_path

from flint import fmpq, nmod_mat, nmod_poly

binary = run_path(str(Path(__file__).with_name("singular-transition.py")))
P = globals().get("trace_prime", 1000003)
Y = nmod_poly([0, 1], P)


def inv(x):
    return pow(x, -1, P)


def modq(x):
    x = fmpq(x)
    return int(x.p) * inv(int(x.q)) % P


def mat(rows):
    return nmod_mat(rows, P)


def evaluate(row, n, A, B):
    out = [0] * (n + 1)
    for (i, j, k), x in row.items():
        assert 0 <= i <= n
        out[i] += modq(x) * pow(A, j, P) * pow(B, k, P)
    return [x % P for x in out]


# Homogeneous binary polynomials are stored at t=1.
def bracket(f, m, g, n):
    return n * f.derivative() * g - m * f * g.derivative()


def integral(f, degree):
    assert len(f) <= degree + 1 or not f
    return (
        nmod_poly([0], P)
        if not f
        else nmod_poly([int(x) * inv(degree + 1 - i) % P for i, x in enumerate(f)], P)
    )


def gauge(n, e, A, B):
    # e=1 for H_2=y^2, e=2 for H_1=t.
    H = 1 + B * Y**2 + A * Y**3
    h = Y**2 if e == 1 else Y**0
    zero = 0 * Y

    def diff_power(v):
        return v * H ** (v - 1) * h if v else zero

    def pair(f, g):
        assert len(f) <= n + 1 and len(g) <= n - e + 1
        return (
            [int(f[i]) for i in range(n + 1)],
            [int(g[i]) for i in range(n - e + 1)],
        )

    for v in [*range(1, (n + 2) // 3 + 1), 0]:
        if (n + 2 - 3 * v) % 2:
            continue
        p = (n + 2 - 3 * v) // 2
        W = dW = zero
        for j in range(p + v - 1, -1, -1):
            i = j + 1 - p
            F = dF = zero
            if i >= 0:
                coeff = (j + 1) * comb(v, i) * Y**i
                F = coeff * H ** (v - i)
                dF = coeff * diff_power(v - i)
            m = n - 2 * j - 1
            L = F + bracket(H, 3, W, m)
            dL = dF + bracket(h, 3 - e, W, m) + bracket(H, 3, dW, m - e)
            if j:
                W = -integral(L, m + 1)
                dW = -integral(dL, m + 1 - e)
        yield pair(L, dL)
    for q in range((n - 2) // 3 + 1):
        ell = n - 2 - 3 * q
        Ht = 3 * H - Y * H.derivative()
        ht = (3 - e) * h - Y * h.derivative()
        yield pair(-(Y**ell) * H**q * Ht, -(Y**ell) * (diff_power(q) * Ht + H**q * ht))


def fields(J):
    A = J * inv(27) % P
    B = -inv(3) % P
    out = {}
    for n in range(4, 19):
        ker = mat([evaluate(g, n, A, B) for _, g in binary["KG"](n)])
        out[n] = [ker]
        for e in (1, 2):
            if n + e > 18:
                continue
            m = n + e
            D, F = map(mat, zip(*gauge(m, e, A, B)))
            # Check the unvaried columns and the quadratic variation by the
            # independent monomial recursion of singular-transition.py.
            cols = binary["cols"](m)
            assert D == mat([evaluate(L[0], m, A, B) for _, L in cols])
            if e == 1:
                assert F == mat([evaluate(L[2], n, A, B) for _, L in cols])
            R, k = D.rref()
            assert k == len(cols)
            slots = [next(j for j in range(m + 1) if R[i, j]) for i in range(k)]
            q = mat([[a[i] for i in slots] for a in D.tolist()])
            rhs = -(q.inv() * F * ker.transpose()).transpose()
            t = nmod_mat(ker.nrows(), m + 1, P)
            for li, i in enumerate(slots):
                for row in range(ker.nrows()):
                    t[row, i] = rhs[row, li]
            assert not any((t * D.transpose() + ker * F.transpose()).entries())
            out[n].append(t)
    return out


def main():
    # Keep only low J values. C++ checks the ordering against the full list.
    roots = defaultdict(list)
    for c in range(P):
        j = c * (3 - c * c) % P
        if 2 < j < 1000:
            roots[j].append(c)
    values = sorted(j for j, v in roots.items() if len(v) == 3)[:37]
    assert len(values) == 37
    for J in values:
        data = fields(J)
        for c in roots[J]:
            d = (c * c - 1) * inv(3) % P
            print(c, d)
            H = {}
            for n in range(4, 19):
                H[n] = mat(
                    [
                        [
                            comb(n - h, i - h)
                            * pow(d, h, P)
                            * pow(-c * inv(3), i - h, P)
                            % P
                            if i >= h
                            else 0
                            for h in range((n + 1) // 2)
                        ]
                        for i in range(n + 1)
                    ]
                )
            for n, W in data.items():
                for e, t in enumerate(W):
                    z = t
                    if e == 1:
                        z = t * (-d * inv(2) % P)
                        u = c * inv(2 * d) % P
                        v = inv(6 * d)
                        for row in range(z.nrows()):
                            for i in range(n + 1):
                                a = int(W[0][row, i])
                                z[row, i + 1] = int(z[row, i + 1]) + u * (i + 1) * a % P
                                z[row, i] = int(z[row, i]) + v * (n + 1 - i) * a % P
                    if e == 2:
                        z = t * inv(d)
                    print(*(z * H[n + e]).entries())


if __name__ == "__main__":
    main()
