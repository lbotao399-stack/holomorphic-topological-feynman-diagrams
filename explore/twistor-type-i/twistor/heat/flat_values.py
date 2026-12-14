"""Grounded solve, exterior incidence, cycle minors and labelled scalar jumps."""

from flint import fmpq_mat as Mat, fmpq as Q
from math import comb, factorial, prod
from random import Random
from hashlib import sha256
import json


def gram_check(n, seed):
    # Two rails with n+1 rungs. The tree uses one rail and all rungs.
    rng = Random(seed)
    tree = [(2 * i, 2 * i + 2) for i in range(n)] + [
        (2 * i, 2 * i + 1) for i in range(n + 1)
    ]
    other = [(2 * i + 1, 2 * i + 3) for i in range(n)]
    pairs = tree + other
    m = 2 * n + 1
    e = len(pairs)
    order = list(range(e))
    rng.shuffle(order)
    read = [order.index(i) for i in range(e)]
    edges = [pairs[i] if not n or rng.randrange(2) else pairs[i][::-1] for i in order]
    B = Mat([[int(i == a) - int(i == b) for i in range(m)] for a, b in edges])
    time = [rng.randrange(1, 16) for _ in edges]
    L = Mat(
        [
            [sum(B[t, a] * B[t, b] / time[t] for t in range(e)) for b in range(m)]
            for a in range(m)
        ]
    )
    source = Mat([[rng.randrange(-9, 10) for _ in range(3)] for _ in range(m)])
    V = L.inv() * source
    drop = B * V
    y = Mat([[drop[i, a] / time[i] for a in range(3)] for i in range(e)])
    assert B.transpose() * y == source
    U = L.det() * prod(time)
    front = Mat([[B[i, j] for j in range(m)] for i in read[:m]])
    block = Mat([[B[i, j] for j in range(m)] for i in read[m:]]) if n else None
    twist = (-1) ** sum(
        u > v for j, v in enumerate(read) for u in read[:j]
    ) * front.det()
    if n:
        X = -block * front.inv()
        C = Mat(
            [
                [
                    (twist if r == 0 else 1) * (X[r, u] if u < m else int(u - m == r))
                    for u in order
                ]
                for r in range(n)
            ]
        )
        assert (C * B) == Mat(n, m)
        assert (
            Mat([[C[r, i] * time[i] for i in range(e)] for r in range(n)])
            * C.transpose()
        ).det() == U
    W = [[C[r, i] * y[i, a] for i in range(e)] for a in range(3) for r in range(n)]
    density = Mat([time] + W).det() / sum(t * t for t in time) / U**3
    assert density
    # Rows are taken in the original vertex frame, root omitted.
    rows = [
        [B[i, v] * int(a == b) for v in range(m) for b in range(3)]
        for i in range(e)
        for a in range(3)
    ]
    determinants = []
    for j in range(e):
        large = Mat(
            [
                rows[3 * i + a] + [y[i, a] * int(i == f) for f in range(e) if f != j]
                for i in range(e)
                for a in range(3)
            ]
        )
        expanded = (-1) ** j * large.det()
        # A separate evaluation by decomposing the ordinary two-forms.
        minor = []
        mult = Q(1)
        for i in range(e):
            R = rows[3 * i : 3 * i + 3]
            if i == j:
                minor.extend(R)
                continue
            h = next(a for a in range(3) if y[i, a])
            mult *= Q((-1) ** h) / y[i, h]
            for a in range(3):
                if a != h:
                    minor.append(
                        [y[i, h] * x - y[i, a] * u for x, u in zip(R[a], R[h])]
                    )
        assert Mat(minor).det() * mult == expanded
        assert expanded == (-1) ** comb(n, 2) * time[j] * U**3 * density
        # Differentiate in each of two independent signed edge shifts.
        # Taylor series for the linear Gaussian source with displacement.
        coeff = [Q(1)] + [Q(0)] * 6
        J = Q(0)
        for i in range(e):
            a = [rng.randint(-5, 5) for _ in range(3)]
            c = sum(a[k] * y[i, k] for k in range(3)) * (-1 if i % 2 else 1)
            J += c
            coeff = [
                sum(comb(s, h) * coeff[s - h] * c**h for h in range(s + 1))
                for s in range(7)
            ]
        for s in range(7):
            assert coeff[s] == J**s
        determinants.append(str(expanded * J**6))
    return dict(
        loops=n,
        marks=e,
        tree_sign=int(twist),
        density=str(density),
        sixth=sha256(" ".join(determinants).encode()).hexdigest(),
    )


def disk(s):
    # Only the two tangential rows survive the initial normal wedge.
    P = [(i * 2 + 3, i * i - 5) for i in range(s)]
    p = (3, -1)
    V = (2, 1, 3)
    u = (-2, 5)

    def wave(a):
        return tuple(sum(P[i][j] for i in range(s) if a >> i & 1) for j in range(2))

    def wedge(x, y):
        return x[0] * y[1] - x[1] * y[0]

    def plus(x, y):
        return tuple(a + b for a, b in zip(x, y))

    def product(a):
        return 7 * V[0] + V[1] * a[0] + V[2] * a[1]

    def root(n):
        return Q(factorial(2 * n), 4**n * factorial(n))

    values = []
    allslots = (1 << s) - 1
    for sign in (1, -1):
        total = Q(0)
        for a in range(1 << s):
            q = plus(u, wave(a))
            v = product(q) + (sign - 2) * V[0]
            rest = allslots ^ a
            c = rest
            while True:
                total += (
                    Q(sign, 2)
                    * factorial(a.bit_count())
                    * root(c.bit_count())
                    * root((rest ^ c).bit_count())
                    * v
                    * wedge(q, plus(p, wave(c)))
                )
                if not c:
                    break
                c = (c - 1) & rest
        values.append(total)
    simplified = Q(0)
    for a in range(1 << s):
        b = allslots ^ a
        q = plus(u, wave(a))
        v = product(q) - 2 * V[0]
        simplified -= (
            factorial(a.bit_count())
            * factorial(b.bit_count())
            * v
            * (wedge(q, p) + Q(1, 2) * wedge(q, wave(b)))
        )
    assert values[1] - values[0] == simplified
    return [s, *map(str, values), str(simplified)]


if __name__ == "__main__":
    rows = [gram_check(n, 4200 + n) for n in range(13)]
    print(
        json.dumps(
            dict(
                rows=rows,
                marks=sum(a["marks"] for a in rows),
                disk=[disk(i) for i in range(9)],
            ),
            indent=2,
        )
    )
