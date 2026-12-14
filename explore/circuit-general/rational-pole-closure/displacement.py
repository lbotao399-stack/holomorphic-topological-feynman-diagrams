"""Direct mixed theta checks and the finite height formula on K4."""

from fractions import Fraction as Q
from itertools import combinations
from math import prod, factorial, comb
from hashlib import sha256
import json, sys
from pathlib import Path
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code"))
from htk.graph import theta
from htk.brute import density, currents


def rising(q, m):
    return prod(q + i for i in range(m))


def simplex(nodes, m):
    # Exponential generating coefficients by the Dirichlet moments.
    a = [1] + [0] * m
    for x in nodes:
        for i in range(1, m + 1):
            a[i] += x * a[i - 1]
    h = len(nodes) - 1
    return [Q(q * factorial(h), factorial(h + i)) for i, q in enumerate(a)]


def convolution(a, b):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(len(a))]


def test(h, m):
    # c=1, a_i=i, b_i=(h+1)i.
    G, _ = theta(h + 1, h + 1, 1)
    A = [[int(j == i) for i in range(h)] for j in range(h)]
    B = [[z * (h + 1) for z in r] for r in A]
    L = [A[0]] + A + B
    for k in range(3):
        t = [Q(1 + (j * 11 + k * 3) % 13, 3 + k) for j in range(2 * h + 2)] + [Q(1)]
        a, b = t[: h + 1], t[h + 1 : -1]
        x, y = sum(a), sum(b)
        U = x * y + x + y
        z = density(G, t, L, T=1, check_basic=True)
        assert z.radicand == U
        assert z.coeff * 2 * U ** (h + 1) == (-1) ** (h * (h + 1) // 2) * (h + 1) ** h
        I = sum(currents(G, t, L)[-1])
        assert I * U == x * y + y * sum(i * u for i, u in enumerate(a)) + x * (
            h + 1
        ) * sum(i * u for i, u in enumerate(b))
    a = list(range(h + 1))
    b = [j * (h + 1) for j in a]
    p = convolution(simplex(a, m), simplex(b, m))
    p = convolution(p, [Q(1, factorial(i)) for i in range(m + 1)])
    k = [(-1) ** j * Q(2 * h + 1, 2 * j + 2 * h + 1) * z for j, z in enumerate(p)]
    table = []
    for u in a:
        for v in b:
            t = prod(u - w for w in a if w != u) * prod(v - w for w in b if w != v)
            table.append((1 + u + v, Q(1, t)))
    assert len(set(d for d, q in table)) == (h + 1) ** 2
    for j, y in enumerate(k):
        power = sum(q * d ** (j + 2 * h) for d, q in table)
        assert (
            y
            == Q(
                factorial(h) ** 2 * (2 * h + 1) * (-1) ** j,
                factorial(j + 2 * h) * (2 * j + 2 * h + 1),
            )
            * power
        )
        binom = (-1) ** j * rising(Q(1, 2) - h, 2 * h + j) / factorial(2 * h + j)
        assert y * rising(h + Q(3, 2), j) == power * binom * factorial(h) ** 2 / rising(
            Q(1, 2) - h, 2 * h
        )
    # The ODE from (2 theta -2H +1) s^(2H) K followed
    # by the monic constant-coefficient exponential annihilator.
    y = [Q(0)] * (2 * h) + [(2 * j + 2 * h + 1) * v for j, v in enumerate(k)]
    for d, _ in table:
        y = [d * v + (i + 1) * y[i + 1] for i, v in enumerate(y[:-1])]
    assert y and not any(y)
    return dict(
        h=h,
        volume=comb(2 * h + 2, h + 1) - 1,
        orders=[len(table), len(table) + 1],
        coefficients=len(k),
        differential_rows=len(y),
        coefficient_hash=sha256(str(k).encode()).hexdigest(),
    )


def unit():
    from initial import U, E

    B = 1 + 2 ** (E + 3) * factorial(E + 2)

    def height(v):
        return sum(
            B ** (E - 2 - i) * 2 ** (j + 1) * v[i] * v[j]
            for i, j in combinations(range(E), 2)
        )

    w = [height(u[1:] + (3 - sum(u[1:]),)) for u in U]
    count = 0
    for t in combinations(range(len(U)), E):
        M = fmpz_mat([U[i] for i in t])
        d = int(M.det())
        if not d:
            continue
        l = (M.inv() * fmpz_mat([[w[i]] for i in t])).transpose().tolist()[0]
        q = [v - sum(x * y for x, y in zip(u, l)) for u, v in zip(U, w)]
        if min(q) < 0:
            continue
        assert q.count(0) == E and abs(d) == 1
        count += 1
    assert count == 42
    return count


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                tetrahedron_unit_cells=unit(), theta=[test(h, 90) for h in range(1, 9)]
            ),
            indent=2,
        )
    )
