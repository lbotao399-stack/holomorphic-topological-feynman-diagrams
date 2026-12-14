"""Independent polynomial interpolation and linear root checks of the cone formula."""

import sys
from pathlib import Path
from functools import cache
from itertools import permutations, combinations, product
from math import factorial, comb
from hashlib import sha256
import json

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Poly

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "explore/five-d-cs-costello/order-six/planar/triangle"
sys.path.insert(0, str(P))
from tri import tri, sign, diags, orientation


def direct_two():
    counts = [0, 0]
    for seed in range(20):

        def point(j):
            a = [1 + (j % 7), 2 + (j * 5) % 19, 1 + (j * 11) % 23]
            return tuple(Q(x, sum(a)) for x in a)

        u, v = point(9 * seed + 4), point(19 * seed + 11)
        ratios = [a / b for a, b in zip(u, v)]
        if len(set(ratios)) < 3:
            continue
        ku, kv = min(ratios), 1 / max(ratios)
        allpoints = [(0, 0), (1, 0), (0, 1), u[1:], v[1:]]
        for x, y in product((Q(1, 17), Q(2, 13), Q(7, 15), Q(17, 20)), repeat=2):
            if x == ku or y == kv:
                continue
            inside = x < ku and y < kv
            if inside:
                a, b = Q(7) / (1 / x - 1 / ku), Q(11) / (1 / y - 1 / kv)
                if a == b:
                    continue
                want = max(a, b)
            successes = []
            for perm, T in product(((0, 1, 2, 3, 4), (0, 1, 2, 4, 3)), tri(2)):
                E = diags(T)
                edges = [(perm[i], perm[j]) for i, j in E]
                R = []
                for i, t in ((3, x), (4, y)):
                    R.append([int(a >= 3 and b >= 3) - t * int(i in (a, b)) for a, b in edges])
                for k, i in product((0, 1), (3, 4)):
                    R.append(
                        [
                            (int(i == a) - int(i == b)) * (allpoints[a][k] - allpoints[b][k])
                            for a, b in edges
                        ]
                    )
                L = Matrix(R)
                if not L.det():
                    continue
                sol = L.solve(Matrix([[x * 7], [y * 11], [0], [0], [0], [0]]))
                if not all(sol[j, 0] > 0 for j in range(6)):
                    continue
                assert orientation(T) * sign(perm) * L.det() > 0
                successes.append(sol[E.index((3, 4)), 0])
            assert successes == ([want] if inside else [])
            counts[int(inside)] += 1
    return counts


def sample(h, k):
    T = tri(h)[k]
    E = diags(T)
    times = [(17 * i + 3) % 11 + 1 for i in range(len(E))]

    def metric(v):
        return Matrix(
            [
                [
                    sum(
                        w * (int(i == a) - int(i == b)) * (int(j == a) - int(j == b))
                        for w, (a, b) in zip(v, E)
                    )
                    for j in range(3, h + 3)
                ]
                for i in range(3, h + 3)
            ]
        )

    M = metric(times)
    RHS = Matrix(
        [
            [sum(w for w, (a, b) in zip(times, E) if (a, b) == (j, i)) for j in (1, 2)]
            for i in range(3, h + 3)
        ]
    )
    Y = [(0, 0), (1, 0), (0, 1), *M.solve(RHS).tolist()]
    H = Matrix(
        [
            [(int(a == i) - int(b == i)) * (Y[a][j] - Y[b][j]) for a, b in E]
            for j, i in product((0, 1), range(3, h + 3))
        ]
    )
    # Select the leftmost independent columns, then solve for the complementary tangent vectors.
    pivots = []
    for i in range(3 * h):
        K = Matrix([[H[j, k] for k in pivots + [i]] for j in range(2 * h)])
        if K.rank() > len(pivots):
            pivots.append(i)
            basis = K
    free = sorted(set(range(3 * h)) - set(pivots))
    assert len(free) == h
    coeff = basis.solve(-Matrix([[H[j, k] for k in free] for j in range(2 * h)]))
    B = []
    for a in range(h):
        B.append(
            [
                coeff[pivots.index(i), a] if i in pivots else int(i == free[a])
                for i in range(3 * h)
            ]
        )
    assert (H * Matrix(B).transpose()).rank() == 0
    orient = orientation(T) * (1 if Matrix(B + H.tolist()).det() > 0 else -1)
    return M, [metric(x) for x in B], orient


def pfaffian_polynomial_value(M, T, z):
    h = M.nrows()

    def twist(A, constant=None):
        return Matrix(
            [
                [
                    (constant if constant is not None else A[i, j]) if i == j else z * A[i, j]
                    for j in range(h)
                ]
                for i in range(h)
            ]
        )

    N = twist(M, 81)
    J = N.inv() * N.det()
    L = [twist(a) for a in T]
    R = {(i, j): L[i] * J * L[j] - L[j] * J * L[i] for i, j in combinations(range(h), 2)}

    @cache
    def expand(rows, cols):
        if not rows:
            return Q(1)
        i = rows[0]
        total = Q()
        for j in rows[1:]:
            left = tuple(t for t in rows if t not in (i, j))
            for a, b in combinations(cols, 2):
                right = tuple(t for t in cols if t not in (a, b))
                total += (
                    sign((i, j) + left)
                    * sign((a, b) + right)
                    * R[a, b][i, j]
                    * expand(left, right)
                )
        return total

    idx = tuple(range(h))
    return expand(idx, idx) / (4 ** (h // 2)), N.det()


def interpolate(rows):
    ans = Poly()
    v = Poly([1])
    for k, y in enumerate(rows):
        ans += v * ((y - ans(k)) / v(k))
        v *= Poly([-k, 1])
    return ans


def check(rec):
    h, k, n = (rec[t] for t in ("h", "disk", "through"))
    M, T, orient = sample(h, k)
    values = [pfaffian_polynomial_value(M, T, t) for t in range(h * (h + 1) // 2 + 2)]
    top = interpolate([v[0] for v in values])
    den = interpolate([v[1] for v in values])
    assert top.degree() <= h * (h + 1) // 2 and den.degree() <= h
    X = den * (1 / den[0]) - 1
    assert X[0] == 0
    term = Poly([Q(orient, 81 ** (h * (h + 1) // 2))])
    S = term
    for i in range(n):
        term = (term * X * Q(-h - 1 - 2 * i, 2 * i + 2)).truncate(n + 1)
        S += term
    ans = (top * S).truncate(n + 1)
    rows = [str(ans[i]) for i in range(n + 1)]
    digest = sha256((" ".join(rows) + "\n").encode()).hexdigest()
    assert digest == rec["sha256"] and str(ans[h // 2]) == rec["leading"]
    return dict(
        h=h, disk=k, points=len(values), degrees=[top.degree(), den.degree()], coefficients=rows
    )


def pair_coeff(j, row):
    b = Q(2 * j + 1, 2)

    def R(x):
        return (
            b
            * b
            * (
                (3 * b - 2) / x
                + (3 * b + 2) / (x + 1)
                + (5 * b + 1) / (x * x)
                + (b + 1) / (x + 1) ** 2
            )
        )

    for m in range(1, 7):
        x = Q(m)
        assert (
            R(x) - R(x + 1) - 6 * b**3 / x**2
            == 4 * b * b * (x + 1 - b) / (x * (x + 1) * (x + 2)) ** 2
        )
    assert R(b) == 6 * b * b + 3 * b + 1
    weight = Q(-2 * comb(2 * j, j), 4**j * (2 * j + 1))
    result = [
        weight * (R(b) + 6 * b**3 * sum(Q(4, (2 * k + 1) ** 2) for k in range(j))),
        -3 * b**3 * weight,
    ]
    assert list(map(str, result)) == row
    return j


def tail(row):
    h = row["h"]
    # Iterative branching by either differentiating along the curve or restricting to a facet.
    states = {(h, 1): 1}
    for _ in range(h):
        dest = {}
        for (n, d), a in states.items():
            for key, b in [((n, n * d + 4 * h), a), ((n - 1, d), a * (3 * h + 1))]:
                dest[key] = dest.get(key, 0) + b
        states = dest
    roots = sum(a * d**n for (n, d), a in states.items())
    assert roots == row["rolle"]
    m = max(1, 3 * h - 6)
    pre = (
        roots * len(tri(h)) * factorial(h) * 408**h * (2 * h) ** (h // 2) * 4**m * factorial(m)
    )
    assert pre == row["prefactor"]

    def ok(k):
        return 10**12 * pre**2 * (k + 1) ** (2 * (m - 1)) < 2 ** (3 * k)

    N = row["first_even_N_for_1e6_denominator"]
    assert ok(N) and not any(ok(i) for i in range(0, N, 2))
    return [h, roots, N]


if __name__ == "__main__":
    data = json.loads((P / "hermite.json").read_text())
    print(
        json.dumps(
            dict(
                outside_inside_rectangle_tests=direct_two(),
                pair_coefficients=[
                    pair_coeff(j, row)
                    for j, row in enumerate(data["pair_weights_1_over_pi_and_pi"])
                ],
                interpolations=[check(d) for d in data["samples"]],
                tail_checks=[tail(d) for d in data["tails"]],
            ),
            indent=2,
        )
    )
