"""Exact exterior and character tests for the minimum derivative row."""

from fractions import Fraction
from itertools import product, permutations, combinations
from math import factorial, comb
from pathlib import Path
import json
import sys

import sympy as s
import finite_tags

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "finiteN_k2" / "threshold-quantum")
)
import qn
import su2lib as S


def normalize():
    box = S.Box((1, 1, 1, 1, 1))
    z = box.monomial([(S.C1, 0), (S.C2, 0)])
    ans = []
    for i in range(3):
        for j in range(3):
            v = qn.Qn(box, box.monomial([(S.BETA[i], 1), (S.GAMMA[j], 2)]), 1)
            value = v.get(next(iter(z)), 0) * S.BETA_SIGN[i] / next(iter(z.values()))
            assert value == -8 * (i == j)
            ans.append(int(value))
    return ans


def plus(*terms):
    z = {}
    for a in terms:
        for i, x in a.items():
            z[i] = z.get(i, 0) + x
    return {k: v for k, v in z.items() if v}


def scale(a, t):
    return {k: v * t for k, v in a.items() if v * t}


def wedge(a, b):
    z = {}
    for i, x in a.items():
        for j, y in b.items():
            if i & j:
                continue
            m = j
            v = x * y
            while m:
                bit = m & -m
                if (i // bit).bit_count() % 2:
                    v = -v
                m -= bit
            z[i | j] = z.get(i | j, 0) + v
    return {k: v for k, v in z.items() if v}


def check_odd(n):
    labels = range(n)
    x = [{1 << (2 * i): 1} for i in labels]
    y = [{1 << (2 * i + 1): 1} for i in labels]
    lam = [2**i + i**2 for i in labels]
    m = {
        (i, j): wedge(plus(x[i], scale(x[j], -1)), plus(y[i], scale(y[j], -1)))
        for i, j in product(labels, repeat=2)
    }
    w = {
        (i, j): scale(u, Fraction(-2, lam[i] - lam[j])) if i != j else {}
        for (i, j), u in m.items()
    }
    for i, j, k in product(labels, repeat=3):
        assert wedge(w[i, k], w[k, j]) == wedge(w[i, j], plus(w[i, k], w[k, j]))
    # Decorate curvature entries by independent, unequal derivative values.
    cur = {(i, j): scale(u, 13**i + 2**j + i * j + 1) for (i, j), u in m.items()}
    power = cur
    for r in range(1, n + 1):
        assert all(not power[i, i] for i in labels)
        if r == n:
            assert not any(power.values())
        else:
            power = {
                (i, j): plus(*(wedge(power[i, k], cur[k, j]) for k in labels))
                for i, j in product(labels, repeat=2)
            }
    trace = plus(*(wedge(x[i], y[i]) for i in labels))
    p = {0: 1}
    for r in range(1, n + 1):
        p = wedge(p, trace)
        assert len(p) == comb(n, r)
        assert p[(1 << (2 * r)) - 1] == factorial(r)
    assert not wedge(p, trace)
    return dict(
        N=n,
        covariance_identities=n**3,
        zero_diagonal_checks=n**2,
        top_ghost=factorial(n),
    )


def polarized_dimensions():
    # Three row monomials with alternating signs under exchanging rows.
    # Group the unordered triples under color permutations. An odd
    # stabilizer forces the signed sum to vanish.
    def signed_orbits(rows):
        columns = list(permutations(range(3)))
        action = {row: [tuple(row[j] for j in pi) for pi in columns] for row in rows}
        live = 0
        for triple in combinations(rows, 3):
            for image in zip(*(action[row] for row in triple)):
                sorted_image = tuple(sorted(image))
                if sorted_image < triple or (
                    sorted_image == triple and finite_tags.sign(image) == -1
                ):
                    break
            else:
                live += 1
        return live

    def dimension(n, a, b):
        num = (
            n**3
            - 3 * n * n
            + 2 * n
            + 3 * (a**3 - 3 * n * a + 2 * a)
            + 2 * (b**3 - 3 * b * b + 2 * n)
        )
        assert num % 36 == 0
        return num // 36

    counts = []
    for p in range(3, 10):
        rows = [r for r in product(range(p - 2), repeat=3) if sum(r) <= p - 3]
        mix = signed_orbits(rows)
        pure = signed_orbits([r for r in rows if sum(r) == p - 3])
        assert mix == dimension(comb(p, 3), (p - 1) ** 2 // 4, p // 3)
        assert pure == dimension(comb(p - 1, 2), (p - 1) // 2, int(p % 3 == 0))
        counts.append(dict(degree=p, inhomogeneous=mix, homogeneous=pure))
    return counts


def mass_integrals():
    mu, z11, z12, z21, z22 = s.symbols("mu z11 z12 z21 z22")
    det = (mu + z11) * (mu + z22) - z12 * z21
    a1, a2, a3 = s.symbols("a1 a2 a3")
    x, y, z = finite_tags.w

    def directional(f):
        return sum(t * s.diff(f, u) for u, t in zip((x, y, z), (a1, a2, a3)))

    data = [x**3, directional(y**4), directional(directional(z**5))]
    values = [
        s.expand(polynomial).coeff(u, 3) for polynomial, u in zip(data, (x, y, z))
    ]
    tag = s.prod(values)
    assert tag == 80 * a2 * a3**2
    quartic = finite_tags.quartic(6 * x * y * z)
    assert quartic == 24
    results = []
    for n in range(3, 9):

        def integrate(*entries):
            value = s.diff(det**n, *entries).subs({u: 0 for u in (z11, z12, z21, z22)})
            return int(value.coeff(mu, 2 * n - len(entries)))

        alternating = 3 * (integrate(z12, z11, z21) - integrate(z11, z11, z22))
        assert alternating == -3 * n * (n - 1) * (n + 1)
        tetra = int(quartic) * integrate(z11, z11, z11, z11)
        assert tetra == 24 * n * (n - 1) * (n - 2) * (n - 3)
        scalar = tag * integrate(z11, z11, z11) * factorial(3)
        assert scalar == 480 * n * (n - 1) * (n - 2) * a2 * a3**2
        results.append(
            dict(
                N=n,
                matrix_cubic=alternating * factorial(3),
                scalar_cubic=tetra * factorial(4),
                scalar_quintic=str(scalar),
            )
        )
    return results


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                fan=normalize(),
                exterior=[check_odd(n) for n in range(1, 8)],
                dimensions=polarized_dimensions(),
                integrated=mass_integrals(),
            ),
            indent=2,
        )
    )
