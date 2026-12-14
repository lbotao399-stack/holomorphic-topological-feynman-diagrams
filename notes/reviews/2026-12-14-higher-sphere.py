from itertools import combinations, product, permutations
from collections import defaultdict
import json


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def det(k):
    return sum(
        k[0][j] * (k[1][j - 2] * k[2][j - 1] - k[1][j - 1] * k[2][j - 2])
        for j in range(3)
    )


pairs = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def exchange(k, v, i, j):
    p = dot(v[i], k[j])
    q = dot(v[j], k[i])
    a = tuple(x + y for x, y in zip(k[i], k[j]))
    b = tuple(p * y - q * x for x, y in zip(v[i], v[j]))
    assert dot(a, b) == 0
    T = [(a, b)] + [(k[m], v[m]) for m in range(5) if m not in (i, j)]
    x, y = zip(*T)
    U = [[dot(v0, w) for w in x] for v0 in y]
    return det(x), (-1) ** (i + j - 1) * sum(
        U[h][l] * U[l][h] * U[r][s] * U[s][r] for h, l, r, s in pairs
    )


def test(k, v):
    assert not any(map(sum, zip(*k))) and not any(map(dot, k, v))
    F = defaultdict(int)
    ops = []
    for i, j in combinations(range(5), 2):
        a, b = exchange(k, v, i, j)
        ops.append([i, j, a, b])
        if a:
            F[abs(a)] += b if a > 0 else -b
    return dict(k=k, v=v, partial=ops, terms={a: b for a, b in F.items() if b})


base = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
r = test(
    base + ((-1, 0, 1), (0, -1, -2)),
    (base[2], (0, 0, -1), base[1], base[1], (0, -2, 1)),
)


def ranks():
    from flint import fmpz_mat as H

    grid = list(product(range(2), repeat=4))

    def dual(i, b, j):
        if i == j:
            return 0
        A = [k for k in range(4) if k != i]
        return int(j == A[b]) - int(j == A[2])

    def norm(b):
        return sum(
            dual(i, b[i], j) * dual(j, b[j], i) * dual(k, b[k], l) * dual(l, b[l], k)
            for i, j, k, l in pairs
        )

    v = H([[norm(b)] for b in grid])
    assert v.rank() == 1
    checks = []
    for sign in (1, -1):
        rows = []
        for j in range(3):
            p = list(range(4))
            p[j], p[j + 1] = p[j + 1], p[j]
            for b in grid:
                row = []
                for a in grid:
                    t = 1
                    for i in range(4):
                        k = [s for s in range(4) if s != i][a[i]]
                        t *= dual(p[i], b[p[i]], p[k])
                    row.append(t - sign * int(a == b))
                rows.append(row)
        Z = H(rows)
        assert sign == -1 or not (Z * v).rank()
        checks.append(Z.rank())
    assert checks == [15, 16]
    return dict(diagonal=checks, evaluations=list(map(int, v.entries())))


def symbolic():
    import sympy as s

    x = s.symbols("x")
    k = base + ((x - 1, 0, -1), (-x, -1, 0))
    v = (base[1], base[0], base[0], base[1], (1, -x, 0))
    assert not any(map(dot, k, v)) and not any(map(sum, zip(*k)))
    answer = {}
    for i, j in combinations(range(5), 2):
        a, b = map(s.factor, exchange(k, v, i, j))
        if a * b != 0:
            answer[f"{i},{j}"] = [str(a), str(b)]
    assert set(answer) == {"0,2", "2,4"}
    return answer


def first_power():
    from flint import fmpz_mpoly_ctx

    x, y, z = fmpz_mpoly_ctx.get(("x", "y", "z")).gens()
    k = base + ((x, y, z), (-1 - x, -1 - y, -1 - z))
    options = [[a for a in base if a != b] for b in base] + [
        [(b, -a, 0), (c, 0, -a)] for a, b, c in k[-2:]
    ]
    n = 0
    for v in product(*options):
        assert not any(map(dot, k, v))
        assert (
            sum(
                a * b
                for a, b in (exchange(k, v, i, j) for i, j in combinations(range(5), 2))
            )
            == 0
        )
        n += 1
    return n


assert r["terms"] == {1: 4, 2: -2}
print(
    json.dumps(
        dict(ranks=ranks(), source=r, symbolic=symbolic(), linear_tests=first_power()),
        indent=1,
    )
)
