"""Exact super-polynomial, color and trace checks for regular-action.md."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import prod

# Exterior variables d_1,d_2,d_3,h_x,h_y,k_x,k_y.
# Ordinary variables a_1,a_2,a_3,b_1,b_2,b_3,p_x,p_y,q_x,q_y,lambda_x,lambda_y,x,y.
ne = 14
zero_powers = (0,) * ne


def add(*terms):
    ans = Counter()
    for t in terms:
        ans.update(t)
    return {m: c for m, c in ans.items() if c}


def scaled(k, p):
    return {m: k * c for m, c in p.items() if k * c}


@lru_cache(maxsize=None)
def ordered(u, v):
    return (-1) ** sum(
        (v & ((1 << i) - 1)).bit_count() for i in range(7) if u & (1 << i)
    )


def mul(*terms):
    out = {(0, zero_powers): 1}
    for t in terms:
        z = Counter()
        for (ma, pa), ca in out.items():
            for (mb, pb), cb in t.items():
                if ma & mb:
                    continue
                key = ma | mb, tuple(a + b for a, b in zip(pa, pb))
                z[key] += ca * cb * ordered(ma, mb)
        out = {m: c for m, c in z.items() if c}
    return out


def exterior(mask):
    return {(mask, zero_powers): 1}


def even(index):
    key = tuple(int(k == index) for k in range(ne))
    return {(0, key): 1}


def minus(p):
    return scaled(-1, p)


def deriv(p, i, odd):
    z = {}
    for (mask, powers), c in p.items():
        if odd:
            if mask & (1 << i):
                z[mask ^ (1 << i), powers] = c * ordered(1 << i, mask)
        elif powers[i]:
            key = list(powers)
            key[i] -= 1
            z[mask, tuple(key)] = c * powers[i]
    return z


def dot(a, b):
    return add(*(mul(x, y) for x, y in zip(a, b)))


def delta(a, p):
    return dot(a, [deriv(p, i, True) for i in range(3)])


def at_zero(p):
    return {key: v for key, v in p.items() if not key[0] & 7}


def kernel_checks():
    a, b, p, q, lam = (
        [even(i) for i in seq]
        for seq in (range(3), range(3, 6), [6, 7], [8, 9], [10, 11])
    )
    h, k = ([exterior(1 << i) for i in seq] for seq in ([3, 4], [5, 6]))
    D = exterior(7)
    eta = dot(h, lam)
    zeta = dot(k, lam)
    H = delta(a, D)
    Hb = delta(b, D)
    omega = minus(delta(a, Hb))
    left = [add(x, y) for x, y in zip(p, lam)]
    raw = add(minus(delta(b, D)), mul(dot(k, left), D))
    raw = add(delta(a, raw), minus(mul(dot(h, left), raw)))
    # Reverse the marked origin. D(-d)=-D(d) and d' derivative is -d derivative.
    rev_lam = [minus(add(x, y, z)) for x, y, z in zip(lam, p, q)]
    rev_left = [add(x, y) for x, y in zip(q, rev_lam)]
    rev = add(delta(a, minus(D)), mul(dot(h, rev_left), minus(D)))
    rev = add(minus(delta(b, rev)), minus(mul(dot(k, rev_left), rev)))
    assert rev == raw
    for i in range(2):
        # Compare the coefficients of x and y in both exponential factors.
        assert minus(lam[i]) == add(p[i], q[i], rev_lam[i])
        assert add(lam[i], p[i], q[i]) == minus(rev_lam[i])
    tests = 0
    raw_terms = 0
    for mask in range(8):
        f = exterior(mask)
        R = add(delta(a, f), mul(dot(h, p), f))
        assert not add(delta(a, R), mul(dot(h, p), R))
        VR = add(delta(b, R), mul(dot(k, p), R))
        scalar = add(omega, mul(eta, Hb), minus(mul(zeta, H)), mul(D, zeta, eta))
        formula = add(
            mul(scalar, at_zero(R)), minus(mul(add(H, mul(D, eta)), at_zero(VR)))
        )
        actual = mul(raw, R)
        assert actual == formula
        raw_terms += len(actual)
        tests += 1
    return dict(
        exterior_primitives=tests,
        nonzero_output_terms=raw_terms,
        edge_terms=len(raw),
        swapped_terms=len(rev),
    )


def radial(cutoff):
    a = [even(i) for i in range(3)]
    rho = [exterior(1 << i) for i in range(3)]
    h = [exterior(1 << i) for i in range(3, 5)]
    x = [even(i) for i in [12, 13]]

    def U(p):
        return add(delta(a, p), dot(h, [deriv(p, i, False) for i in [12, 13]]))

    def K(p):
        return add(
            dot(rho, [deriv(p, i, False) for i in range(3)]),
            dot(x, [deriv(p, i, True) for i in range(3, 5)]),
        )

    tests = 0
    for r in range(8):
        for i in range(cutoff + 1):
            for j in range(cutoff - i + 1):
                base = mul(exterior(r), *([x[0]] * i + [x[1]] * j))
                for direction in a + h:
                    term = mul(base, direction)
                    assert add(U(K(term)), K(U(term))) == scaled(
                        r.bit_count() + i + j + 1, term
                    )
                    assert not U(U(term))
                    tests += 1
    return tests


def matrix_tests(n, sl, limit):
    def mat(f):
        return [[f(i, j) for j in range(n)] for i in range(n)]

    def mul_matrix(A, B):
        return mat(lambda i, j: sum(A[i][k] * B[k][j] for k in range(n)))

    def tr(A):
        return sum(A[i][i] for i in range(n))

    I = mat(lambda i, j: int(i == j))
    spectrum = [2 * j - n + 1 for j in range(n)]
    assert sum(spectrum) == 0
    Z = mat(lambda i, j: (5 * i * i + 3 * i * j - 7 * j + 4) % 17 - 8)
    if sl:
        c = tr(Z)
        Z = mat(lambda i, j: n * Z[i][j] - c * I[i][j])
    comm = mat(lambda i, j: (spectrum[i] - spectrum[j]) * Z[i][j])
    powers = [I]
    for p in range(limit):
        powers.append(mul_matrix(powers[-1], Z))
    defects = Counter()
    stats = Counter()
    for u, mu in enumerate(spectrum):
        # Lagrange polynomial defining the u-th rank-one matrix.
        q = [F(1)]
        for nu in spectrum:
            if nu == mu:
                continue
            t = [F(0)] * (len(q) + 1)
            for i, c in enumerate(q):
                t[i + 1] += c / (mu - nu)
                t[i] -= nu * c / (mu - nu)
            q = t

        def commute(i, j):
            return sum(
                q[k] * spectrum[i] ** a * comm[i][j] * spectrum[j] ** (k - a - 1)
                for k in range(1, n)
                for a in range(k)
            )

        transformed = mat(commute)
        assert transformed == mat(lambda i, j: (int(i == u) - int(j == u)) * Z[i][j])
        assert all(
            sum(a * t**i for i, a in enumerate(q)) == int(j == u)
            for j, t in enumerate(spectrum)
        )
        for p in range(1, limit + 1):
            residual = sum(
                Z[u][u] ** (p - 1 - m)
                * sum(transformed[u][j] * powers[m][j][u] for j in range(n))
                for m in range(1, p)
            )
            assert residual == powers[p][u][u] - Z[u][u] ** p
            stats["exchange_entries"] += 1
            defects[p] += residual
    for p in range(1, limit + 1):
        assert defects[p] == tr(powers[p]) - sum(Z[i][i] ** p for i in range(n))
        stats["trace_tests"] += 1
        stats["noncommuting"] += bool(defects[p])
    # Matrix of trace pairing on full diagonal units or adjacent traceless differences.
    d = n - int(sl)
    if sl:
        columns = [[int(i == a) - int(i == a + 1) for a in range(d)] for i in range(n)]
        gram_inverse = [
            [F((min(a, b) + 1) * (n - 1 - max(a, b)), n) for b in range(d)]
            for a in range(d)
        ]
    else:
        columns = gram_inverse = I
    for i, j in product(range(n), repeat=2):
        assert sum(
            columns[i][a] * columns[j][b] * gram_inverse[a][b]
            for a, b in product(range(d), repeat=2)
        ) == int(i == j) - F(sl, n)
        stats["metric_entries"] += 1
    return stats


if __name__ == "__main__":
    counts = Counter()
    for n, sl in product(range(2, 10), [False, True]):
        counts.update(matrix_tests(n, sl, 12))
    print(
        json.dumps(
            {
                "momentum": kernel_checks(),
                "potential_identities": radial(8),
                "ranks": list(range(2, 10)),
                "color": dict(counts),
            },
            indent=2,
            sort_keys=True,
        )
    )
