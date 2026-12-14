"""Exact lower bound for the two-share terminal numerator space on graph 289."""

from hashlib import sha256
from itertools import product, combinations
from math import factorial, prod, isqrt
from flint import nmod_mat as Mod, fmpq as Q, fmpq_mat as Matrix
import json
import verify_20261213_bulk3_angular as base

P = 1000081
check = base.check
support = sorted(product(range(5), repeat=2), key=lambda e: (sum(e), e))
basis = [(i, j) for i, j in support if 1 <= i + j <= 5 and (i, j) != (1, 0)]
edges = tuple(map(tuple, base.DATA[289]["edges"]))
terminal = tuple(map(tuple, base.ROUTES["routes"]["289"]["edges"]))


def beta(i, j):
    return Q(factorial(i) * factorial(j), factorial(1 + i + j))


def moments(a, b):
    """Pair a share monomial with each of the 17 basis polynomials."""

    def entry(i, j):
        return beta(a + i, 4 - i) * beta(b + j, 4 - j)

    return [entry(i, j) - (entry(1, 0) if (i, j) == (0, 1) else 0) for i, j in basis]


def pivots(matrix):
    reduced, n = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i, j]) for i in range(n)]


def inv(x):
    return pow(int(x), -1, P)


def mod(x):
    return int(x.p) * inv(x.q) % P


def original():
    """Evaluate the signed log Jacobian in original segment order."""
    inc = base.incidence(edges, list(range(12)))
    selected = []
    free = []
    for j in range(16):
        if Mod([inc[k] for k in selected + [j]], P).rank() > len(selected):
            selected.append(j)
        else:
            free.append(j)
    initial = Mod([inc[k] for k in selected], P).inv()
    block = -Mod([inc[k] for k in free], P) * initial
    cycles = [
        [
            int(e == j) if e in free else int(block[r, selected.index(e)])
            for e in range(16)
        ]
        for r, j in enumerate(free)
    ]
    orientation = Matrix(
        Matrix(inc).transpose().tolist()
        + [[int(v) - P if int(v) > P // 2 else int(v) for v in row] for row in cycles]
    ).det()
    check(orientation, "Cycle orientation")
    sign = -1 if orientation > 0 else 1
    flow = Mod(
        [
            [
                int(initial[8 + i, selected.index(j)]) if j in selected else 0
                for i in range(3)
            ]
            for j in range(16)
        ],
        P,
    )
    C = Mod(cycles, P)

    def compute(t):
        M = Mod([[(c * r) % P for c, r in zip(row, t)] for row in cycles], P)
        H = M * C.transpose()
        y = flow - C.transpose() * H.inv() * M * flow
        jac = Mod(
            [
                [(c * int(y[j, i])) % P for j, c in enumerate(row[:-1])]
                for i in range(3)
                for row in cycles
            ],
            P,
        )
        return sign * int(jac.det()) * pow(int(H.det()), -3, P) * prod(t[:-1]) % P

    reverse = base.original(289)
    for j in [5, 9]:
        e = [(i + j) ** 2 + i + 1 for i in range(16)]
        check(compute(e) == mod(reverse(list(map(Q, e)))[0]), "Modular sign and scale")
    return compute


def quadrature():
    """Open exact quadratures. The nodes lie in the prime field."""
    rule = [
        ((1 - r) * inv(2) % P, w * inv(18) % P)
        for r, w in ((0, 8), (226114, 5), (-226114, 5))
    ]
    rule2 = [((1 - r) * inv(2) % P, inv(2)) for r in (321523, -321523)]
    for nodes, d in ((rule, 5), (rule2, 3)):
        check(
            all(
                (sum(w * x**i for x, w in nodes) - inv(i + 1)) % P == 0
                for i in range(d + 1)
            ),
            "Quadrature order",
        )
    return rule, rule2


def star(x, y, z):
    d = inv(x + y + z)
    return x * y * d % P, x * z * d % P, y * z * d % P


def evaluate(t, solve, rule, rule2, grid):
    vec = [0] * 25
    for ratio, w in rule2:
        a, b, c = star(t[1, 2] * inv(ratio) % P, t[1, 3], t[2, 3])
        d, e, h = star(t[1, 2] * inv(1 - ratio) % P, t[1, 7], t[2, 7])
        for (m, u), (n, v) in product(rule, repeat=2):
            r = w * u * v * inv(ratio * (1 - ratio) * m * (1 - m) * n * (1 - n)) % P
            for j, (p, q) in enumerate(grid):
                lengths = [
                    a,
                    b,
                    c,
                    d,
                    t[1, 5],
                    e,
                    t[2, 6],
                    t[3, 5] * m,
                    t[3, 6] * n,
                    h,
                    t[3, 5] * (1 - m),
                    t[5, 7] * p,
                    t[3, 6] * (1 - n),
                    t[6, 7] * q,
                    t[5, 7] * (1 - p),
                    t[6, 7] * (1 - q),
                ]
                vec[j] = (
                    vec[j] + r * inv(p * (1 - p) * q * (1 - q)) * solve(lengths)
                ) % P
    return vec


def check_rank():
    check(all(P % j for j in range(2, isqrt(P) + 1)), "Prime")
    slots = pivots(Matrix([moments(*a) for a in support]).transpose())
    selection = [support[i] for i in slots]
    pairing = Matrix([moments(*a) for a in selection])
    check(len(basis) == len(slots) == 17 and pairing.det(), "Pairing")
    rule, rule2 = quadrature()
    solve = original()
    grid = list(product([i * inv(8) % P for i in range(1, 6)], repeat=2))
    sample = []
    for i in range(17):
        lengths = [
            1 + int.from_bytes(sha256(f"289/{i}/{j}".encode()).digest(), "big") % 8192
            for j in range(11)
        ]
        row = evaluate(dict(zip(terminal, lengths)), solve, rule, rule2, grid)
        sample.append(row)
    samples = Mod(sample, P)

    def values(p, q):
        def one(i, j):
            return (p**i * (1 - p) ** (4 - i) * q**j * (1 - q) ** (4 - j)) % P

        return [
            (one(i, j) - (one(1, 0) if (i, j) == (0, 1) else 0)) % P for i, j in basis
        ]

    gridmat = Mod([values(*pq) for pq in grid], P)
    piv = pivots(gridmat.transpose())
    square = Mod([gridmat.tolist()[i] for i in piv], P)
    data = Mod([samples.transpose().tolist()[i] for i in piv], P)
    coeffs = square.inv() * data
    check(gridmat * coeffs == samples.transpose(), "Extra values")
    paired = Mod([[mod(x) for x in row] for row in pairing.tolist()], P) * coeffs
    check(paired.det(), "Moment determinant")
    return dict(
        prime=P,
        basis=basis,
        ordered_moments=selection,
        pairing_determinant=str(pairing.det()),
        grid_nodes=piv,
        rank=samples.rank(),
        jacobians=17 * 25 * 18,
        moment_minor=int(paired.det()),
    )


if __name__ == "__main__":
    print(json.dumps(check_rank(), sort_keys=True, indent=1))
