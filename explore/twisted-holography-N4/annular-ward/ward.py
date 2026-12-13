"""Exact tests for equivariant D3 seam, tangent cut and cochain conventions."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product


def reduce15(coefficients):
    # Cyclotomic polynomial Phi_15 = x^8-x^7+x^5-x^4+x^3-x+1.
    a = [0] * 15
    for exponent, c in coefficients.items():
        a[exponent % 15] += c
    for i in range(14, 7, -1):
        for j, w in enumerate((1, -1, 0, 1, -1, 1, 0, -1, 1)):
            a[i - 8 + j] -= w * a[i]
    assert a[8:] == [0] * 7
    return tuple(a[:8])


def mul(a, b):
    out = Counter()
    for j, u in a.items():
        for k, v in b.items():
            out[(j + k) % 15] += u * v
    return out


def seam():
    marks = [[Counter() for _ in range(8)] for i in range(3)]
    normal = [Counter() for i in range(3)]
    for a, b in product(range(5), repeat=2):
        r = [1 + 3 * a, 1 + 3 * b, (-2 - 3 * a - 3 * b) % 15]
        assert sum(r) % 15 == 0 and 0 not in r
        forward = inverse = {0: 1}
        for j in r:
            forward = mul(forward, {0: 1, j: -1})
            inverse = mul(inverse, {0: 1, 15 - j: -1})
        assert any(reduce15(inverse))
        disks = mul(forward, inverse)
        ext = Counter()
        for state in range(8):
            w = sum(r[i] for i in range(3) if state & (1 << i))
            ext[w % 15] += (-1) ** state.bit_count()
            for i in range(3):
                marks[i][state][(w - r[i]) % 15] += 1
                marks[i][state][(w + r[i]) % 15] -= 1
        assert reduce15(disks) == reduce15(mul(ext, inverse))
        for i in range(3):
            normal[i].update(mul(forward, {15 - r[i]: 1, r[i]: -1}))
    rows = []
    for i in range(3):
        row = []
        for state in range(8):
            z = reduce15(marks[i][state])
            target = int(state == 1 << i) - int(state == (7 ^ (1 << i)))
            assert z == (25 * target, 0, 0, 0, 0, 0, 0, 0)
            row.append(target)
        assert reduce15(normal[i]) == (-50, 0, 0, 0, 0, 0, 0, 0)
        assert sum(t * (-1) ** state.bit_count() for state, t in enumerate(row)) == -2
        rows.append(row)
    return dict(geometric_graphs=25, mark_in_exterior_mask_order=rows, trace=[-2] * 3)


def adjoint():
    # Direct double commutator trace for all matrix units including center.
    result = {}
    for N in range(2, 7):
        units = list(product(range(N), repeat=2))

        def bracket(left, right):
            a, b = left
            c, d = right
            if b == c:
                yield (a, d), 1
            if a == d:
                yield (c, b), -1

        num = 0
        for x, y in product(units, repeat=2):
            trace = sum(
                u * v
                for k in units
                for h, v in bracket(y, k)
                for l, u in bracket(x, h)
                if l == k
            )
            assert trace == 2 * N * (x == y[::-1]) - 2 * (x[0] == x[1]) * (y[0] == y[1])
            num += 1
        result[N] = num
    return result


def permutation_sign(w):
    return (-1) ** sum(x > y for i, x in enumerate(w) for y in w[i + 1 :])


def det(rows):
    total = 0
    for p in permutations(range(len(rows))):
        term = permutation_sign(p)
        for row, col in zip(rows, p):
            term *= row[col]
        total += term
    return total


def orientations():
    # All coefficients by polarization of the two homogeneous exterior factors.
    lines = [
        ((1, 0, -1, 0), (0, 1, 0, -1)),
        ((1, 0, 0, 0), (0, 1, 0, 0)),
        ((0, 0, 1, 0), (0, 0, 0, 1)),
    ]
    polynomials = []
    for cut in range(3):
        terms = Counter()
        i, j = [a for a in range(3) if a != cut]
        for l, m in product(range(4), repeat=2):
            rows = []
            for a, (x, y) in enumerate(lines):
                if a == cut:
                    rows.extend([x, y])
                else:
                    k = l if a == i else m
                    rows.append([x[k] * v - y[k] * u for u, v in zip(x, y)])
            terms[tuple(sorted((l, m)))] += (-1) ** cut * det(rows)
        assert {k: t for k, t in terms.items() if t} == {(0, 3): 1, (1, 2): -1}
        polynomials.append([terms[(0, 3)], terms[(1, 2)]])
    # Odd letters are each external B and each beta. Remove from rightmost edge.
    signs = []
    for order in [(0, 1, 2), (2, 0, 1)]:
        word = ["B1", 1, "B2", 2, 0]
        s = []
        for b in order:
            s.append((-1) ** word.index(b))
            word.remove(b)
        assert word == ["B1", "B2"] and s[0] * s[1] * s[2] == -1
        signs.append(s)
    return dict(cut_polynomials=polynomials, wick_left_derivatives=signs)


def heat_bridge():
    checks = 0
    for times in product(range(1, 8), repeat=3):
        a, b, c = map(Q, times)
        T = a + b + c
        L = [[1 / a + 1 / b, -1 / a], [-1 / a, 1 / a + 1 / c]]
        h = det(L)
        assert h == T / (a * b * c)
        covariance = [
            [2 * L[1][1] / h, -2 * L[0][1] / h],
            [-2 * L[1][0] / h, 2 * L[0][0] / h],
        ]
        assert det(covariance) == 4 / h
        # Strip pi^-2. Two orientations cancel the order-two factorial.
        raw = -Q(64, 32**3) * 16 / h**2 * 2 * det(covariance) / (a * b * c) ** 3
        assert raw == -Q(1, 4) / T**3
        cuts = []
        for j in range(3):
            t = Q(times[j])
            p, q = [Q(times[i]) for i in range(3) if i != j]
            jac = [[(T - p) / T**2, -p / T**2], [-q / T**2, (T - q) / T**2]]
            assert det(jac) == t / T**3
            # Duhamel heat diagonal uses t/T fraction times J^2 K_T.
            assert raw * t == -Q(4 * 2, 32 * T**2) * t / T == -det(jac) / 4
            cuts.append(raw * t)
        assert sum(cuts) == -1 / (4 * T**2)
        checks += 1
    return checks


def comparison():
    # Coefficients strip N, g^2 and pi^-2. Two odd ghosts give
    # -2 in the first wedge and i^2 gives a second minus.
    tau = Q(1, 2)
    normal = Q(-2, 2) * tau
    ch2 = Q((-2) * (-1), 2 * (-4))
    end = 2 * ch2
    euclidean_orientation = -1
    ordered_wick = -1
    volume = 2
    scalar = normal * end * euclidean_orientation * ordered_wick / volume
    via_cut = -Q(1, 4) * Q(1, 2) * tau * 2 * (-1)
    assert scalar == via_cut
    raised = scalar / (2 * 2**2)
    return dict(
        ch2_E=str(ch2),
        ch2_End_over_N=str(end),
        fundamental_mark=str(normal),
        first_jet=str(scalar),
        raised_spinor=str(raised),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                seam=seam(),
                adjoint_pairs=adjoint(),
                signs=orientations(),
                heat_bridges=heat_bridge(),
                relative_units=comparison(),
            ),
            indent=2,
        )
    )
