"""Ward action on the high positions and the complete two polynomial identities."""

from itertools import permutations
from pathlib import Path
from runpy import run_path

import sympy as sp


def ward():
    # Five-dimensional volume in the given order. Keep potentials modulo p.
    l0, l1, k2, k3, h = sp.symbols("l0 l1 k2 k3 h")
    coord = sp.eye(5)
    e = coord[:, 4]
    p = sp.Matrix([0, 0, k2, k3, h])
    l = sp.Matrix([l0, l1, 0, 0, 0])
    v = sp.Matrix([l1, -l0, 0, 0, 0])
    u = sp.Matrix([0, 0, k3, -k2, 0])
    tests = [e, v, u, l]

    def action(a, b, i):
        state = tests[i]
        if i in (1, 2):
            return a * b.dot(state) - b * a.dot(state)
        return sp.Matrix(
            [sp.Matrix.hstack(coord[:, j], a, b, p, state).det() for j in range(5)]
        )

    count = 0
    for i in range(4):
        for j in (2, 3):
            c = coord[:, j]
            diff = [0 * e, 0 * e, e, -v][i]
            wedge = [v, 0 * e, l, 0 * e][i]
            assert action(e, c, i) == u[j] * diff
            assert action(l, c, i) == u[j] * wedge
            count += 2
        assert action(coord[:, 2], coord[:, 3], i) == h * diff - int(i == 2) * p
        count += 1
    print("volume and contraction identities", count)


def sign(order):
    return sp.LeviCivita(*order)


def exterior():
    # Coordinates eta_0,...,eta_3,rho_0,...,rho_3. Apply the three odd
    # actions directly to the four input masks, keeping exterior signs.
    A, B, H = sp.Matrix(3, 4, sp.symbols("a:12")).tolist()
    P = sp.symbols("p:4")
    for s, i, j, k in permutations(range(4)):
        value = 0
        for u, v in permutations(range(4), 2):
            if s in (u, v):
                continue
            (b,) = set(range(4)) - {s, u, v}
            for idx, w in enumerate([i, j, k]):
                m, n = [q for q in (i, j, k) if q != w]
                value += (
                    (-1) ** (3 + idx)
                    * H[w]
                    * A[u]
                    * B[v]
                    * sign([u, v, s, b])
                    * P[b]
                    * (A[m] * B[n] - A[n] * B[m])
                )
        a = sp.Matrix([H, A, B])[:, [i, j, k]].det()
        b = sp.Matrix([[int(r == s) for r in range(4)], A, B, P]).det()
        assert sp.expand(value + a * b) == 0
    print("signed exterior expansions", 24)


def poly(z, i):
    x, y, t = [q - z[i] for k, q in enumerate(z) if k != i]
    a = x + y + t
    b = x * y + x * t + y * t
    c = x * y * t
    return sp.Matrix(
        [
            a**4 * b - 243 * c**2,
            a**2 * b**2 - 81 * c**2,
            b**3 - 27 * c**2,
            a**3 * c - 27 * c**2,
            a * b * c - 9 * c**2,
        ]
    )


def solve():
    z = sp.symbols("z:3") + (0,)
    pol = sp.Matrix.hstack(*[poly(z, i) for i in range(4)])
    rows = []
    for w in [sp.ones(4, 1), sp.Matrix(z)]:
        coeffs = [sp.Poly(q, *z[:3]).as_dict() for q in pol * w]
        rows.extend([c.get(t, 0) for c in coeffs] for t in sorted(set().union(*coeffs)))
    R = sp.Matrix(rows)
    basis = sp.Matrix([[27, -172, 256, 33, 0], [6, -37, 52, 0, 33]]).T
    assert R.rank() == 3 and R * basis == sp.zeros(len(rows), 2)
    print(
        "sextic coefficient rows",
        len(rows),
        "rank",
        R.rank(),
        "kernel basis",
        basis.T.tolist(),
    )
    return basis


def projection(basis):
    data = run_path(str(Path(__file__).with_name("tangent.py")))

    def data_at(L):
        x, y, z = [
            sp.Matrix([a[:2], b[:2]]).det()
            for a, b in ((L[1], L[2]), (L[2], L[0]), (L[0], L[1]))
        ]
        return (x, y, z, sp.Integer(0)), sp.Matrix(L[:3]).det()

    rows = []
    for L in data["HIGH4"]:
        z, d = data_at(L)
        a, b, c = [q - z[0] for q in z[1:]]
        x, y, w = a + b + c, a * b + b * c + c * a, a * b * c
        scale = L[0][0] * z[0] * d * (a - b) * (a - c) * (b - c)
        rows.append([scale * q for q in (x**3, x * y, w)])
    four = sp.Matrix(rows)
    three = []
    for L in data["HIGH3"]:
        z, d = data_at(L)
        three.append((d * (z[0] - z[1]) * poly(z, 3).T * basis).tolist()[0])
    H = sp.Matrix(three)
    T = sp.Matrix(
        [
            list(map(int, s.split()))
            for s in Path(__file__)
            .with_name("tangent.log")
            .read_text()
            .splitlines()[:-1]
        ]
    )
    p = data["P"]
    assert four.det() % p and H[:2, :].det() % p
    test = T[9:, :] - H * H[:2, :].inv_mod(p) * T[9:11, :]
    # The difference must be spanned by the first nine tests. Use
    # the first eleven to compute all fourteen coordinate rows.
    assert (test * T[:11, :].inv_mod(p))[:, 9:].applyfunc(lambda x: x % p) == sp.zeros(
        5, 2
    )
    left = T[:11, :].inv_mod(p)
    assert (left * T[:11, :]).applyfunc(lambda x: x % p) == sp.eye(11)
    print(
        "independent minors modulo",
        p,
        "four",
        four.det() % p,
        "three",
        H[:2, :].det() % p,
        "eleven",
        T[:11, :].det() % p,
    )
    print(
        "last three rows on the first nine-row kernel",
        (H[2:, :] * H[:2, :].inv_mod(p)).applyfunc(lambda x: x % p).tolist(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ward()
    exterior()
    projection(solve())
