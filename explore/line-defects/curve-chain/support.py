"""Test-polynomial, order and integrated common-scale checks."""

import json
from itertools import product
from math import factorial, prod
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_mpoly_ctx

from all_graphs import laplacian, count


def witness(H, d, n, edges, profile):
    E = len(edges)
    q = E - n
    k = sum(profile)
    assert len(profile) == E and n == (H - 1) * q - d
    for m in range(1, 1 << E):
        c, b = count(n, edges, m)
        assert m.bit_count() >= H * c + (H - d if b else 1)
    ring = fmpq_mpoly_ctx.get([f"x{i}" for i in range(H * n)])
    w = list(ring.gens())
    eps = [Q((-1) ** (i % H), 2 + i * i) for i in range(H * n)]
    x = w + [Q(-1, 2)] + [0] * (H - 1) + [Q(1, 2)] + [0] * (H - 1)
    x = [c + ring.constant(0) for c in x]
    forms = []
    Y = []
    for e, (a, b) in enumerate(edges):
        for u in range(H):
            forms.append(
                [
                    int(u == f) * (int(j == b) - int(j == a))
                    for j in range(n)
                    for f in range(H)
                ]
                + ([int(u == 1) * (int(n + 1 == b) - int(n + 1 == a))] if d else [])
            )
            Y.append(x[H * b + u] - x[H * a + u])

    M = ring.constant(0)
    slots = [q - int(j == 1) * d for j in range(H)]
    for colors in product(range(H), repeat=E):
        if any(colors.count(j) != slots[j] for j in range(H)):
            continue
        rows = [e * H + u for e, u in enumerate(colors)]
        det = Mat([z for j, z in enumerate(forms) if j not in rows]).det()
        if det:
            M += (
                (-1) ** ((sum(rows) + E * (E - 1) // 2) % 2)
                * det
                * prod(Y[r] for r in rows)
            )
    D = prod((-Y[e * H]) ** j for e, j in enumerate(profile))
    M *= D
    raw = []
    for j, z in enumerate(forms):
        raw.append([int(e == j // H) * Y[j](*eps) for e in range(E)] + z)
    assert M(*eps) == Mat(raw).det() * D(*eps)
    assert M
    by_degree = [ring.constant(0) for _ in range(q + k)]
    for mono, c in M.to_dict().items():
        j = sum(mono[::H])
        assert sum(mono) - j == n and j < q + k
        by_degree[j] += c * prod(u**b for u, b in zip(w, mono))

    # In a shape section t[0]=1, perform the exact common scale integral.
    t = [i * i + 1 for i in range(E)]
    U0, U, _, _, v = laplacian(n, edges, t)
    L = Mat(
        [
            [
                sum(
                    Q((int(i == a) - int(i == b)) * (int(j == a) - int(j == b)), s)
                    for s, (a, b) in zip(t, edges)
                )
                for i in range(n)
            ]
            for j in range(n)
        ]
    )
    G = L.inv()
    shifts = [v[i // H] - Q(1, 2) if i % H == 0 else 0 for i in range(H * n)]
    projected = [
        sum(G[i // H, j] * w[H * j + i % H] for j in range(n)) + shifts[i]
        for i in range(H * n)
    ]
    direct = [w[i] + shifts[i] for i in range(H * n)]
    Yhat = M.compose(*projected).to_dict()
    values = [Q(0)] * (q + k)
    squares = values[:]
    fee = U**H * prod(s ** (1 + j) for s, j in zip(t, profile))
    for j, piece in enumerate(by_degree):
        for powers, c in piece.compose(*direct).to_dict().items():
            a = sum(powers[::H])
            assert a <= j
            p = q + k + d - a
            value = c * Yhat.get(powers, 0) * prod(map(factorial, powers))
            coefficient = value * factorial(p - 1) * (U / U0) ** p / fee
            squares[a] += coefficient
            values[j] += coefficient
    assert min(squares) >= 0 and sum(squares) == sum(values) > 0
    return dict(
        variables=n * H,
        terms=len(M),
        tangent_degree=[j for j, x in enumerate(by_degree) if x],
        pole_orders=[q + k + d - j for j, x in enumerate(values) if x],
        sum=str(sum(values)),
        positive_levels=[a for a, s in enumerate(squares) if s > 0],
    )


def check():
    return {
        "triangle": witness(2, 1, 1, [(1, 2), (1, 0), (0, 2)], [1, 1, 0]),
        "chain": witness(3, 1, 1, [(1, 0), (0, 2)], [0, 0]),
        "square_tails": witness(
            3,
            0,
            4,
            [(4, 0), (0, 1), (0, 2), (1, 3), (2, 3), (3, 5)],
            [0, 0, 0, 0, 0, 0],
        ),
        "square_jets": witness(
            3,
            0,
            4,
            [(4, 0), (0, 1), (0, 2), (1, 3), (2, 3), (3, 5)],
            [1, 0, 2, 0, 0, 0],
        ),
        "bridge": witness(
            3,
            1,
            5,
            [(5, 1), (0, 6), (5, 2), (2, 0), (1, 3), (3, 6), (0, 4), (4, 1)],
            [0] * 8,
        ),
        "bridge_jets": witness(
            3,
            1,
            5,
            [(5, 1), (0, 6), (5, 2), (2, 0), (1, 3), (3, 6), (0, 4), (4, 1)],
            [0, 0, 1, 0, 0, 0, 1, 0],
        ),
        "four": witness(4, 0, 3, [(3, 0), (0, 1), (1, 2), (2, 4)], [0, 1, 0, 1]),
        "five": witness(5, 1, 3, [(3, 0), (0, 1), (1, 2), (2, 4)], [0, 1, 0, 0]),
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
