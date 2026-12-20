"""Canonical subquotients from coefficient equations over the rationals."""

import sympy as sp


def block(n, domain, codomain, shifts, target=0, source=0):
    q = sp.zeros(codomain, domain)
    for j, k in enumerate(shifts):
        q[target + j, source + j] = n**k
    return q


def basis(n, d, off):
    u = sp.eye(d)
    back = sp.eye(d)
    for i in range(2 * d):
        j = i % d
        l = (j + 1 + ((i + off) % (d - 1))) % d
        e = sp.zeros(d)
        e[j, l] = (-1) ** i * (i % 3 + 1) * n ** (1 + i % 2)
        u = (sp.eye(d) + e) * u
        back = back * (sp.eye(d) - e)
    assert (u * back - sp.eye(d)).applyfunc(sp.expand) == sp.zeros(d)
    return u, back


def matrices(n, matrix, through):
    return [
        matrix.applyfunc(lambda x, j=j: x.expand().coeff(n, j))
        for j in range(through + 1)
    ]


def toeplitz(coeff, r):
    rows, cols = coeff[0].shape
    return sp.Matrix.vstack(
        *[
            sp.Matrix.hstack(
                *[
                    coeff[i - j] if j <= i else sp.zeros(rows, cols)
                    for j in range(r + 1)
                ]
            )
            for i in range(r + 1)
        ]
    )


def rank(a):
    return a.to_DM().rank()


def test():
    t = sp.Symbol("hbar")
    old = (0, 1, 2, 4)
    new = (0, 1, 1, 3, 6)
    dims = (5, 11, 6)
    u, v, w = [basis(t, d, j) for j, d in enumerate(dims)]
    first = v[0] * block(t, *dims[:2], old) * u[1]
    second = w[0] * block(t, *dims[1:], new, source=len(old)) * v[1]
    assert (second * first).applyfunc(sp.expand) == sp.zeros(dims[-1], dims[0])
    a, b = matrices(t, first, 7), matrices(t, second, 7)
    print("r   dim Z   dim B   page   incoming   outgoing   naive rank Qr")
    ra = rb = 0
    prev_z = prev_b = prev_page = 0
    for r in range(8):
        ta, tb = toeplitz(a, r), toeplitz(b, r)
        # Dimension of possible last outputs when all earlier ones vanish.
        # For kernel projections, remove solutions divisible by hbar.
        left, right = rank(ta), rank(tb)
        bdim = left - ra - rank(a[0])
        zdim = dims[1] - (right - rb) - rank(a[0])
        assert bdim == sum(0 < i <= r for i in old)
        assert zdim == dims[1] - old.count(0) - sum(i <= r for i in new)
        inc = old.count(r) if r else 0
        out = new.count(r) if r else 0
        # The two free columns and the three positive incoming targets
        # complete exactly, though three later become boundaries.
        complete = v[0][:, [1, 2, 3, 9, 10]]
        series = sp.Matrix.vstack(*matrices(t, complete, r))
        assert tb * series == sp.zeros((r + 1) * dims[2], 5)
        assert zdim >= 5 and bdim <= 3
        if r:
            assert prev_z - zdim == out and bdim - prev_b == inc
            assert prev_page - inc - out == zdim - bdim
        print(r, zdim, bdim, zdim - bdim, inc, out, rank(b[r]))
        prev_z, prev_b, prev_page = zdim, bdim, zdim - bdim
        ra, rb = left, right
    assert prev_z == 5 and prev_b == 3 and prev_page == 2
    assert rank(b[2]) and new.count(2) == 0
    print(
        "Four outgoing ranks exhaust the quotient. Three of five completions become targets."
    )


if __name__ == "__main__":
    test()
