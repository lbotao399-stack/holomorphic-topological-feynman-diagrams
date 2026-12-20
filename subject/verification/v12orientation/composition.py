"""Direct Wang (4.7) integrals on two graphs. No Stokes call or canon input."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod

from exact import block_sign, det, order, sign, simplex


def vertices(edges):
    return {v for edge in edges for v in edge}


def tight(d, edges):
    """Check every nonempty edge set. The two-node test excludes self-loops."""
    if not edges or d * len(vertices(edges)) != (d - 1) * len(edges) + d + 1:
        return False
    return all(
        d * len(vertices(f)) >= (d - 1) * size + d + 1
        for size in range(1, len(edges) + 1)
        for f in combinations(edges, size)
    )


def candidates(d, edges):
    valid = []
    for size in range(1, len(edges)):
        for A in combinations(range(1, len(edges) + 1), size):
            sub = [edges[i - 1] for i in A]
            if not tight(d, sub):
                continue
            va = vertices(sub)
            quotient = [
                tuple(-1 if v in va else v for v in edge)
                for j, edge in enumerate(edges, 1)
                if j not in A
            ]
            if tight(d, quotient):
                valid.append(A)
    return valid


def linear_power(weights, n):
    """Simplex integral of the nth power of a linear form by word expansion."""
    return sum(
        prod(weights[j] for j in word)
        * simplex([word.count(i) for i in range(len(weights))])
        for word in product(range(len(weights)), repeat=n)
    )


def parallel(A, coords):
    """Times the unit root, divided by pi^(-2). x=z0-Z, y=z1-Z."""
    (xu, xv), (yu, yv) = coords
    edges = [(xu - yu, xv - yv)] * 2 + [(xu, xv), (yu, yv)]
    assert all(edges[j - 1] == (1, 0) for j in A)
    outer = [e for j, e in enumerate(edges, 1) if j not in A]
    assert all(abs(v) == 1 for u, v in outer)
    weights = [Q(u, v) for u, v in outer]
    r, s = len(A), len(outer)
    integral = Q(0)
    # p holomorphic u powers from x^2/2, q derivatives of the outer Gaussian.
    for p in range(min(2, r - 1) + 1):
        q = r - 1 - p
        assert s - 1 + q == 2 - p
        coefficient = Q(comb(2, p) * xu**p * xv ** (2 - p), 2)
        coefficient *= comb(r - 1, p) * factorial(p) * sign(q) * factorial(2 - p)
        integral += coefficient * linear_power(weights, q)
    integral *= simplex([0] * r)
    # U,V denote conjugate differentials. A,B are projective volume blocks.
    wedge = block_sign(
        "UAVBuv", "UuVvAB", {"U": 1, "V": 1, "A": r - 1, "B": s - 1, "u": 1, "v": 1}
    )
    wedge *= sign(r - 1 + s - 1) * det(coords) * prod(v for _, v in outer)
    return -4 * sign((r - 1) * s) * wedge * integral


def dimension_one():
    faces = candidates(1, [(0, 1), (0, 1), (0, 2), (1, 2)])
    coords = {(1, 2): ((1, 1), (0, 1)), (3,): ((1, 0), (0, 1)), (4,): ((0, 1), (1, 0))}
    assert set(faces) == set(coords)
    values = {A: parallel(A, coords[A]) for A in faces}
    assert values == {(1, 2): -2, (3,): 0, (4,): -2}
    print("d=1 ordered parallel pair and two spokes, coefficients in pi^(-2)")
    report(values, 4, 1)


def determinant_jet(rows, test):
    """Apply a product of 3x3 differential determinants to a degree-six or degree-three jet."""
    answer = 0
    for words in product(permutations(range(1, 4)), repeat=len(rows)):
        derivative = sorted(
            (j, i)
            for row, perm in zip(rows, words, strict=True)
            for j, i in zip(row, perm, strict=True)
        )
        multiplicity = prod(factorial(derivative.count(idx)) for idx in set(derivative))
        parity = prod(order(perm, (1, 2, 3)) for perm in words)
        answer += parity * multiplicity * test.get(tuple(derivative), 0)
    return answer


def beta(x, y):
    assert x > 0 and y > 0
    return Q(factorial(x - 1) * factorial(y - 1), factorial(x + y - 1))


def quotient_moment():
    """Compute the theta(1,3,3) moment. Time 1 fixed, remaining indices 2,...,7."""
    base = [(1, 1), (2, 2), (3, 3), (4, 1), (5, 2)]
    test = {tuple(sorted(base + [(j, 3)])): c for j, c in [(1, 1), (4, -1), (5, -1)]}
    # Entries of Delta times a and b. Each tuple is (direction r_j, time i, scalar).
    left = [(1, i, -1) for i in (5, 6, 7)] + [(4, 5, -1), (5, 6, -1)]
    right = [(1, i, 1) for i in (2, 3, 4)] + [(2, 2, -1), (3, 3, -1)]
    # a also has terms along r2,r3 and b along r4,r5. Alternation kills them.
    polynomial = defaultdict(int)
    for (j, i, c), (k, l, e) in product(left, right):
        polynomial[tuple(sorted((i, l)))] += (
            c * e * determinant_jet([(2, 3, j), (4, 5, k)], test)
        )
    polynomial = {mon: c for mon, c in polynomial.items() if c}
    expected = {(i, j): (-2 if j == 5 else -1) for i in (2, 3, 4) for j in (5, 6, 7)}
    assert polynomial == expected
    angular = defaultdict(Q)
    for mon, c in polynomial.items():
        first = [mon.count(i) for i in (2, 3, 4)]
        second = [mon.count(i) for i in (5, 6, 7)]
        angular[(sum(first) + 2, sum(second) + 2)] += (
            c * simplex(first) * simplex(second)
        )
    assert angular == {(3, 3): Q(-1, 3)}
    # q=p z/(1+p), then the two beta integrals.
    total = sum(
        c * beta(n + 1, 4 - n) * beta(m + n - 3, 4 - m) for (m, n), c in angular.items()
    )
    assert total == Q(-1, 36)
    print("theta quotient jet: -(t2+t3+t4)(2t5+t6+t7)/Delta^5")
    print(
        f"theta quotient after both simplices: -p^3 q^3/(3 Delta^5), integral {total}"
    )
    return total


def jacobian_check():
    """Fixed-divergence derivative of the two chord currents, full rational Jacobian."""
    nonzero = 0
    for seed in range(1, 10):
        t = [None, 1] + [
            Q((seed * i + 3 * i * i) % 17 + 1, seed + 2 * i) for i in range(2, 8)
        ]
        r = [None] + [
            [Q((seed * k + k * k * j + 2 * j) % 19 - 9, k + j) for k in range(1, 4)]
            for j in range(1, 6)
        ]
        T, S = sum(t[1:5]), 1 + sum(t[5:])
        delta = T * S - 1
        a, b = [], []
        for k in range(3):
            x = -sum(t[i] * r[i][k] for i in (1, 2, 3))
            y = r[1][k] - t[5] * r[4][k] - t[6] * r[5][k]
            a.append((S * x + y) / delta)
            b.append((x + T * y) / delta)
        currents = [[r[j][k] + a[k] for k in range(3)] for j in (2, 3)] + [a]
        currents += [[r[j][k] + b[k] for k in range(3)] for j in (4, 5)] + [b]
        derivative = []
        for j, y in enumerate(currents):
            scale = (S, 1) if j < 3 else (1, T)
            derivative.append([-c * w / delta for c in scale for w in y])
        reference = det([r[2], r[3], a]) * det([r[4], r[5], b]) / delta**3
        assert det(derivative) == reference
        nonzero += reference != 0
    assert nonzero
    print(f"theta fixed-divergence Jacobian: 9 exact points, {nonzero} nonzero")


def paired_form(k, l, r, s):
    """Sign from dbar^k A dbar^l B d^k d^l and the two complex orientations."""
    sizes = {"U": k, "A": r - 1, "V": l, "B": s - 1, "u": k, "v": l}
    return block_sign("UAVBuv", "UuVvAB", sizes) * sign(
        comb(k, 2) + comb(l, 2) + (r - 1) * s
    )


def dimension_three():
    edges = [(0, 3), (1, 0), (2, 1), (3, 2), (4, 3), (5, 4), (6, 5), (0, 6)]
    faces = candidates(3, edges)
    assert set(faces) == {(1, 2, 3, 4), (5,), (6,), (7,), (8,)}
    # Contracting edges 5,6,7 evaluates a vanishing coordinate factor.
    values = {A: Q(0) for A in faces}
    box = determinant_jet([(1, 2, 3)], {((1, 1), (2, 2), (3, 3)): 1}) * simplex([0] * 4)
    assert box == Q(1, 6)
    values[(1, 2, 3, 4)] = sign(9) * 2**18 * paired_form(9, 9, 4, 4) * box**2
    # h=u1-v1-v2-v3. Columns are h,u1,u2,u3,v1,v2. Rows u1,u2,u3,v1,v2,v3.
    hol = [[int(j == i + 1) for j in range(6)] for i in range(5)] + [
        [-1, 1, 0, 0, -1, -1]
    ]
    # y -> (r1,r2,r3,r4,r5,a,b) uses the permutation (1,2,3,5,6,4,7).
    transform = det(hol) ** 3 * order((1, 2, 3, 5, 6, 4, 7), range(1, 8)) ** 3
    assert transform == 1
    values[(8,)] = (
        sign(9) * 2**18 * paired_form(3, 15, 1, 7) * transform * quotient_moment()
    )
    assert values[(8,)] == values[(1, 2, 3, 4)] == Q(-(2**18), 36)
    print("d=3 ordered simple theta(1,3,4), coefficients in pi^(-6)")
    report(values, 8, 3)


def report(values, m, d):
    printed = corrected = 0
    for A, c in sorted(values.items()):
        edges = tuple(range(1, m + 1))
        B = tuple(i for i in edges if i not in A)
        original_sign = order(B + A, edges) ** (d + 1)
        printed += original_sign * c
        corrected += original_sign * sign(d * len(A) * len(B)) * c
        print(f"  A={A} C_A={c}")
    assert printed and not corrected
    print(f"  printed (4.7) RHS={printed}, corrected RHS={corrected}, LHS=0")


if __name__ == "__main__":
    dimension_one()
    jacobian_check()
    dimension_three()
