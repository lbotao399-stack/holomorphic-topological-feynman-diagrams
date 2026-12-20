"""Lift a crossing of two mobile intervals in the original rational equations."""

from itertools import product

from flint import nmod_poly
from sympy.ntheory.residue_ntheory import sqrt_mod

PRIME = 917281
GENERATOR = 29
PREC = 9
ONE = nmod_poly([1], PRIME)
EPS = ONE.left_shift(1)
P = 11


def power(x, n):
    return pow(int(x), n, PRIME)


def ip(x):
    return power(x, -1)


def ipv(a):
    return a.inverse_series_trunc(PREC + 2)


def quotient(a, b):
    if not b[0]:
        assert not a[0] and b[1]
        a, b = a.right_shift(1), b.right_shift(1)
    return a.mul_low(ipv(b), PREC)


def initial(k, kind, number, seed):
    # Centre omega = 1. Topological factors theta and p^k/theta.
    p = P
    theta = power(seed, 3 * k)
    a = theta
    b = power(p, k) * ip(theta) % PRIME
    extra = [[], []]
    root = power(GENERATOR, (PRIME - 1) // ((3 - 2 * kind) * k))
    base = ip(seed) if kind == 0 else p * power(seed, -3) % PRIME
    extra[kind] = [base * power(root, j) % PRIME for j in range(number)]

    def K(x):
        return (ip(p) - p) * x * ip((x - p) * (x - ip(p))) % PRIME

    S = sum(K(v) + K(v * p * p) for v in extra[1]) - sum(
        K(u * p**3) + K(u * p) for u in extra[0]
    )
    T = sum(K(v) for v in extra[1]) - sum(K(u * ip(p)) for u in extra[0])
    w1 = ip(1 - power(p, 4 * k) * ip(theta))
    w2 = ip(1 - power(p, 2 * k))
    c = theta * ip(theta - 1) % PRIME
    left = ((-w1 + 2 * w2 - 3 * c) * k - S) * ip(4 * k) % PRIME
    right = (3 * k * c - T) * ip(2 * k) % PRIME
    d = (right - left) % PRIME
    delta = (d * d + 4 * c * (1 - d)) % PRIME
    s = sqrt_mod(delta, PRIME)
    if not s or d == 1:
        return None
    roots = [
        [power(p, -2), 1, 1] + extra[0],
        [power(p, -3), power(p, -1), p] + extra[1],
    ]
    velocity = [
        [left - w2, (left + right + s) * ip(2), (left + right - s) * ip(2)]
        + [0] * len(extra[0]),
        [left - w2 - w1, left, right] + [0] * len(extra[1]),
    ]
    return [a, b], roots, [ONE * (int(y) % PRIME) for row in velocity for y in row]


def evaluate(k, twists, roots, velocity):
    # Matrix entries are d log(Pi_i) / d velocity_j.
    n = len(velocity)
    r = len(roots[0])
    q = P * (ONE + EPS)
    data = roots[0] + roots[1]
    z = [x * (ONE + EPS * y) for x, y in zip(data, velocity)]
    f = [twists[0] * x.pow_trunc(3 * k, PREC) for x in z[:r]]
    f.extend(twists[1] * ipv(x.pow_trunc(k, PREC)) for x in z[r:])
    jac = [[ONE * 0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        jac[i][i] = (3 * k if i < r else -k) * EPS
    for i, j in product(range(r), range(r, n)):
        for fixed, moving in [(P * ONE, q), (ip(P) * ONE, ipv(q))]:
            D = z[j] - fixed * z[i]
            N = z[j] - moving * z[i]
            f[i] = f[i].mul_low(quotient(N, D), PREC)
            f[j] = f[j].mul_low(quotient(D, N), PREC)
            derivative = quotient(z[j] * EPS, N) - quotient(z[j] * EPS, D)
            jac[i][j] += derivative
            jac[j][i] += derivative
            jac[i][i] -= derivative
            jac[j][j] -= derivative
    for j in range(n):
        scale = ipv(ONE + EPS * velocity[j])
        for i in range(n):
            jac[i][j] = jac[i][j].mul_low(scale, PREC)
    return [a.truncate(PREC) for a in f], jac


def improve(f, jac, y, order):
    # The small pivots correspond to the two centres and free spectators.
    n = len(y)
    rows = [row + [quotient(ONE - a, a)] for row, a in zip(jac, f)]
    cols = list(range(n))
    small = 0
    for i in range(n):
        pivots = [(j, l) for j in range(i, n) for l in range(i, n)]
        pivot = next(((j, l) for j, l in pivots if rows[j][l][0]), None)
        if pivot is None:
            small += 1
            pivot = next((j, l) for j, l in pivots if rows[j][l][1])
        j, l = pivot
        rows[i], rows[j] = rows[j], rows[i]
        cols[i], cols[l] = cols[l], cols[i]
        for row in rows:
            row[i], row[l] = row[l], row[i]
        rows[i] = [quotient(cell, rows[i][i]) for cell in rows[i]]
        for j in range(n):
            if j == i:
                continue
            scale = rows[j][i]
            rows[j] = [v - scale.mul_low(w, PREC) for v, w in zip(rows[j], rows[i])]
    assert small == n - 4
    for i, j in enumerate(cols):
        change = rows[i][-1]
        assert not change.truncate(order)
        y[j] = (y[j] + change).truncate(PREC - 1)


def run(k, kind, n):
    for seed in range(3, 100):
        case = initial(k, kind, n, seed)
        if case is not None:
            break
    twists, roots, y = case
    frozen = [p[0] for p in y]
    for j in range(9):
        f, jac = evaluate(k, twists, roots, y)
        assert all(a.truncate(max(1, j)) == ONE for a in f)
        improve(f, jac, y, max(0, j - 1))
        assert y[0][0] == frozen[0]
        for i in [0, 1]:
            l = sum(map(len, roots[:i]))
            assert [a[0] for a in y[l : l + 3]] == frozen[l : l + 3]
    f, _ = evaluate(k, twists, roots, y)
    assert all(a.truncate(8) == ONE for a in f)
    return len(y)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    for k in range(1, 6):
        counts = [run(k, 0, n) for n in range(3 * k + 1)] + [
            run(k, 1, n) for n in range(1, k + 1)
        ]
        print("levels", (3 * k, -k), "cases", len(counts), "equations", sum(counts))
    print("Undivided Bethe operators through order seven modulo", PRIME)
