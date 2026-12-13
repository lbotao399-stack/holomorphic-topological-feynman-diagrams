"""Exact tests of orientation, determinant directions, transfer states and current moments."""

from hashlib import sha256
from math import prod
import json

from flint import fmpq_mat as Matrix, fmpq as Rat
from chain import HERE, Q, A, B, HALF, edges, parts, step, first, word


def chart(s):
    """Check the signed identities where every root pair is (-1,1)."""
    n = 2 * s + 2
    size = 3 * n + 1
    incidence = Matrix([[int(a == v) - int(b == v) for v in range(4 * s + 5)] for a, b in edges(s)])
    chords = (1, 0, 6, *range(9, 9 + 4 * s, 4), *range(9 + 4 * s, size, 2))
    tree = [e for e in range(size) if e not in chords]
    sub = Matrix([incidence.tolist()[j] for j in tree])
    complement = Matrix([incidence.tolist()[j] for j in chords])
    m = -complement * sub.inv()
    C = Matrix(
        [
            [int(i == e) if e in chords else m[j, tree.index(e)] for e in range(size)]
            for j, i in enumerate(chords)
        ]
    )
    assert C * incidence == Matrix(n, 4 * s + 5)
    orientation = (-1) ** (s * (s + 1) // 2)
    tree_count = (C * C.transpose()).det()
    assert Matrix(incidence.transpose().tolist() + C.tolist()).det() == orientation * tree_count

    def unit(j):
        return Matrix([[int(i == j) for i in range(n)]])

    D, W, V = map(unit, range(3))
    columns = [D - W, D - 2 * W, V]
    # First frame from density.md. W=V=(1,0) and D=(2,0).
    flow = [[1, 0], [2, 0], [-1, 0], [0, 0], [-1, 1], [1, 1], [1, 0], [0, 0], [1, -1]]

    # dx0=db+2dt1, dx1=-dt1, dx2=dt7
    def linear(row):
        return [row.get(j, 0) for j in range(size)]

    dx = [linear({1: 2, 2: 1, 3: 1, 4: 1}), linear({1: -1}), linear({7: 1})]
    for i in range(s):
        r = unit(3 + i)
        w = W if i == 0 else V if i == s - 1 else -unit(3 + s + i - 1)
        z = -unit(3 + 2 * s - 2) if i == s - 1 else unit(3 + s + i)
        beta_over_alpha = 1 if i == 0 else -1
        local_pair = 1 if i < s - 1 else -1
        r2 = -local_pair * beta_over_alpha
        w1 = 1 if i in (0, s - 1) else -1
        z1 = local_pair
        flow.extend([[0, r2], [-w1, -r2], [z1, -r2], [w1 - z1, local_pair + r2]])
        for root in (-1, 1):
            columns.append(root * beta_over_alpha * w + r - root * z)
            dx.append(linear({9 + 4 * i + j: Rat(1 + root * int(j >= 2), 2) for j in range(4)}))
    flow.extend([[1, 0], [-1, 1]] * (s - 1))
    assert incidence.transpose() * Matrix(flow) == Matrix(
        [[0, 0]] * (4 * s + 2) + [[1, 0], [-1, 1], [-1, 0]]
    )
    H = [[x * flow[j][a] for j, x in enumerate(row)] for a in range(2) for row in C.tolist()]
    augmented = Matrix(H + dx)
    assert augmented.det() == -Rat(1, 2**s)
    directions = augmented.inv().transpose().tolist()[2 * n :]
    for x, column in zip(directions, columns):
        gram = Matrix([[v * t for v, t in zip(row, x)] for row in C.tolist()]) * C.transpose()
        assert gram == column.transpose() * column
    eta = [
        (-1) ** j * Matrix([v.tolist()[0] for i, v in enumerate(columns) if i != j]).det()
        for j in range(n + 1)
    ]
    assert eta[2] == orientation * 2**s
    assert Matrix([v.tolist()[0] for v in columns]).transpose() * Matrix([eta]).transpose() == Matrix(
        n, 1
    )
    x = [sum(row) for row in zip(*directions)]
    value = (
        x[1] * x[3] * x[7] * prod(x[j] * x[j + 3] - x[j + 1] * x[j + 2] for j in range(9, 9 + 4 * s, 4))
    )
    assert value and orientation * augmented.det() * prod(eta) == value**s
    return (
        incidence,
        int(tree_count),
        dict(
            s=s,
            cycle_sign=orientation,
            tree_count=int(tree_count),
            signed_volume=str(augmented.det()),
            time_factor=str(value),
        ),
    )


def electrical(s, incidence):
    """Evaluate the local tree sum without integration on all edges and all source coefficients."""
    size = 6 * s + 7
    t = [1 + ((3 * i + 5) * (i + s) + 7) % 23 for i in range(size)]
    weights = Matrix([[v / Rat(x) for v in row] for row, x in zip(incidence.tolist(), t)])
    lap = incidence.transpose() * weights
    U = lap.det() * prod(t)
    y = weights * lap.inv() * Matrix([[0, 0, 0]] * (4 * s + 2) + [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    states = {None: [1] + [0] * (3 * size)}
    maximum = 0
    for kind, _, slots, _ in parts(s):
        next_states = {}
        for old, values in states.items():
            for dest, skip, flow in step(kind, old):
                scalar = prod(t[e] for j, e in enumerate(slots) if skip[j])
                out = next_states.setdefault(dest, [0] * (1 + 3 * size))
                for a, w in enumerate(values):
                    out[a] += scalar * w
                for j, e in enumerate(slots):
                    for i, v in enumerate(flow[j]):
                        out[1 + 3 * e + i] += v * scalar * values[0]
        states = next_states
        maximum = max(maximum, len(states))
    assert maximum <= 30 and list(states) == [None]
    assert states[None][0] == U
    assert states[None][1:] == [U * x for row in y.tolist() for x in row]
    return dict(U=str(U), max_states=maximum, current_entries=3 * size)


def verify():
    basis = ((HALF, HALF, -HALF), (1, -1, 0), (0, 0, 1))
    receipt = []
    for s in range(2, 9):
        incidence, _, row = chart(s)
        row.update(electrical(s, incidence))
        k, values = first(s)
        if s == 2:
            base = json.loads((HERE.parent / "scalar.json").read_text())
            assert list(map(str, k)) == base["geometric_pi_3_5_7"]
        assert k == word(s, [])
        if s <= 4:
            selected = range(len(values))
        else:
            selected = (0, 1, 6)
        digest = sha256()
        for e in selected:
            for j, v in enumerate(basis):
                result = word(s, [(e, v)])
                assert result == values[e][j], (s, e, j)
                digest.update((" ".join(map(str, result)) + "\n").encode())
        row.update(bare=list(map(str, k)), first_edges=len(selected), first_sha256=digest.hexdigest())
        if s % 2:
            row.update(A=[str(-x) for x in values[1][2]], B=[str(-x) for x in values[6][1]])
        receipt.append(row)
    ab = word(2, [(0, A), (1, B)])
    # Direct and parallel currents sum to the incoming one.
    aa = word(2, [(0, A), (0, B)])
    ac = word(2, [(2, B), (0, A)])
    assert aa == tuple(x + y for x, y in zip(ab, ac))
    assert ab == (Q(270887, 131064635520), Q(-1305379, 3138418483200), Q(4003, 191294078976))
    return dict(
        cases=receipt, double_slots={str(i): list(map(str, v)) for i, v in enumerate((aa, ab, ac))}
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
