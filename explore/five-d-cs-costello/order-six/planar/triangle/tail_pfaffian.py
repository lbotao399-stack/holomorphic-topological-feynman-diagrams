"""Active signed-tail form: exact Hermite expansion and finite Pfaffian."""

from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
from collections import Counter
from flint import ctx, fmpq as Q, fmpq_series as S, fmpq_mat
from split_tail import coordinates, chord
from tri import tri, key
from support import separator_sets
from hashlib import sha256
import json


def sign(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


def chart(h, T):
    T, Y, W, dW = coordinates(h, T)
    n = h - 2
    R = range(n)
    succ = {f[(f.index(3) + 1) % 3]: f[(f.index(3) + 2) % 3] for f in T if 3 in f}
    order = [min(succ)]
    while succ[order[-1]] != order[0]:
        order.append(succ[order[-1]])
    edges = [chord((3, j)) for j in order]
    scale = sum(W[e] for e in edges)
    dscale = [sum(dW[e][k] for e in edges) for k in R]
    w = {e: t / scale for e, t in W.items()}
    dw = {e: [(dW[e][k] - dscale[k] * t) / scale for k in R] for e, t in w.items()}
    assert sum(w[e] for e in edges) == 1
    assert not any(sum(dw[e][k] for e in edges) for k in R)
    assert fmpq_mat(list(dw.values())).rank() == n
    m = [sum(t for e, t in w.items() if i + 4 in e) for i in R]
    dm = [[sum(d[k] for e, d in dw.items() if i + 4 in e) for k in R] for i in R]
    a = Q(0)
    da = [Q(0)] * n
    for i, j in combinations(order, 2):
        area = (Y[i][0] - Y[3][0]) * (Y[j][1] - Y[3][1]) - (Y[j][0] - Y[3][0]) * (
            Y[i][1] - Y[3][1]
        )
        e, f = chord((3, i)), chord((3, j))
        a += area * w[e] * w[f]
        for k in R:
            da[k] += area * (dw[e][k] * w[f] + w[e] * dw[f][k])
    assert a > 0
    return R, w, dw, m, dm, a, da


def direct(data, limit):
    R, w, dw, m, dm, a, da = data
    links = [e for e in w if min(e) >= 3]
    rows = []
    for degree in range(limit + 1):
        out = [Q(0), Q(0)]
        count = 0
        for term in combinations_with_replacement(links, degree):
            q = Counter(term)
            d = [sum(v for e, v in q.items() if i + 4 in e) for i in R]
            if any(u % 2 == 0 for u in d):
                continue
            N = sum(v for e, v in q.items() if 3 in e)
            assert N % 2 == 0
            count += 1
            factor = Q(2 ** (N // 2 + 2) * factorial(N // 2 + 1))
            for e, v in q.items():
                factor *= w[e] ** v / factorial(v)
            for i in R:
                factor *= prod(range(1, d[i], 2)) / m[i] ** (d[i] // 2)
            P = [
                [
                    sum(v * dw[e][k] / w[e] for e, v in q.items() if i + 4 in e) / 2
                    - d[i] * dm[i][k] / (2 * m[i])
                    for k in R
                ]
                for i in R
            ]
            out[0] += factor * fmpq_mat(P).det()
            for i in R:
                e = (3, i + 4)
                if q[e]:
                    B = P.copy()
                    B[i] = [2 * a * dw[e][k] / w[e] - da[k] for k in R]
                    out[1] += factor * q[e] * fmpq_mat(B).det() / 4
        rows.append((count, *out))
    return rows


def finite(data, x):
    R, w, dw, m, dm, a, da = data
    n = len(R)

    def off(i, j):
        return chord((i + 4, j + 4))

    def det(I, J):
        if not I:
            return Q(1)
        return sum(
            (-1) ** k * M[I[0]][j] * det(I[1:], J[:k] + J[k + 1 :])
            for k, j in enumerate(J)
        )

    M = [[m[i] if i == j else -x * w.get(off(i, j), 0) for j in R] for i in R]
    D = [
        [
            [dm[i][k] if i == j else -x * dw.get(off(i, j), [0] * n)[k] for k in R]
            for j in R
        ]
        for i in R
    ]
    I = list(R)
    J = [I[:k] + I[k + 1 :] for k in R]
    U = det(I, I)
    G = [[(-1) ** (i + j) * det(J[j], J[i]) / U for j in R] for i in R]
    p = [x * w.get((3, i + 4), 0) for i in R]
    dp = [[x * dw.get((3, i + 4), [0] * n)[k] for k in R] for i in R]
    H = [sum(G[i][j] * p[j] for j in R) for i in R]
    gap = 1 - sum(p[i] * H[i] for i in R)
    # Store ordered products of one-forms. Alternation is done only at the end.
    K = {
        (i, j, k, l): sum(D[i][u][k] * G[u][v] * D[v][j][l] for u in R for v in R) / 4
        for i, j in combinations(R, 2)
        for k, l in permutations(R, 2)
    }
    A = [[(dp[i][k] - sum(D[i][j][k] * H[j] for j in R)) / 2 for k in R] for i in R]
    B = [[(2 * a * dp[i][k] - p[i] * da[k]) / 4 for k in R] for i in R]

    def pf(I, s, t, used):
        if not I:
            return (
                Q(factorial(s + 1), prod(range(1, 2 * s, 2))) * (2 / gap) ** (s + 2)
                if t == 0
                else 0
            )
        i = I[0]
        k, l = axes[used : used + 2]
        val = 0
        for u, j in enumerate(I[1:]):
            rest = I[1 : u + 1] + I[u + 2 :]
            v = K[i, j, k, l] * pf(rest, s, t, used + 2)
            v += A[i][k] * A[j][l] * pf(rest, s + 1, t, used + 2)
            if t:
                v += (B[i][k] * A[j][l] + A[i][k] * B[j][l]) * pf(
                    rest, s + 1, t - 1, used + 2
                )
            val += (-1) ** u * v
        return val

    value = [0, 0]
    for axes in permutations(R):
        for t in (0, 1):
            value[t] += sign(axes) * pf(I, 0, t, 0)
    return value, prod(m) / U


def verify(h, label, limit):
    data = chart(h, tri(h - 1)[label])
    ctx.cap = limit + 1
    rows = direct(data, limit)
    value, square = finite(data, S([0, 1]))
    for j in range(2):
        f = value[j] * square.sqrt()
        assert f.prec >= limit + 1
        assert [f[k] for k in range(limit + 1)] == [r[j + 1] for r in rows]
    v, square = finite(data, Q(1))
    exact = 6 * data[-2] * v[0] + v[1]
    assert exact
    return dict(
        interior=h - 1,
        disk=label,
        through=limit,
        terms=[t[0] for t in rows],
        last=[str(x) for x in rows[-1][1:]],
        rational=str(exact),
        radicand=str(square / prod(data[3])),
    )


def classify(seps, root):
    if not seps:
        return "elementary"
    if any(root not in S and root not in I for S, I in seps):
        return "excluded"
    sizes = [len(I) for S, I in seps if root in S]
    if not sizes:
        return "strict"
    if len(sizes) == 1 and sizes[0] % 2:
        return "corner"
    return "excluded"


def count_chains(limit):
    elementary = [0] * (limit + 1)
    pairs = [0] * (limit + 1)
    ending = [0] * (limit + 1)
    chains = [0] * (limit + 1)
    with_child = [0] * (limit + 1)
    for j in range(1, limit + 1):
        for T in tri(j):
            if separator_sets(T):
                continue
            elementary[j] += 1
            pairs[j] += sum(i >= 3 for t in T for i in t)
        ending[j] = j * elementary[j]
        chains[j] = ending[j] + sum(
            (2 * i + 1) * elementary[i] * chains[j - i] for i in range(1, j)
        )
        with_child[j] = sum(pairs[j - k] * elementary[k] for k in range(1, j, 2))
        with_child[j] += sum(
            (2 * i + 1) * elementary[i] * with_child[j - i] for i in range(1, j)
        )
    return [
        dict(
            interior=j,
            elementary=ending[j],
            strict=chains[j] - ending[j],
            corner=with_child[j],
        )
        for j in range(1, limit + 1, 2)
    ]


def census(h):
    cases = []
    counts = Counter()
    classes = Counter()
    for i, T in enumerate(tri(h - 1)):
        seps = separator_sets(T)
        for vertex in range(3, h + 2):

            def swap(j):
                return 3 if j == vertex else vertex if j == 3 else j

            data = chart(h, key(tuple(tuple(map(swap, t)) for t in T)))
            (base, extra), square = finite(data, Q(1))
            total = 6 * data[-2] * base + extra
            row = (bool(base), bool(extra), bool(total))
            kind = classify(seps, vertex)
            assert bool(total) == (kind != "excluded"), (h, i, vertex, kind)
            if kind == "corner":
                assert not base
            classes[kind] += 1
            counts[row] += 1
            cases.append(
                [i, vertex, str(base), str(extra), str(square / prod(data[3]))]
            )
    expected = count_chains(h - 1)[-1]
    for k in ("elementary", "strict", "corner"):
        assert classes[k] == expected[k]
    return dict(
        interior=h - 1,
        by_separator=dict(sorted(classes.items())),
        samples=len(cases),
        counts=sorted(counts.items()),
        digest=sha256(json.dumps(cases).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                controls=[verify(4, 6, 14), verify(6, 12, 9)],
                census=[census(h) for h in (4, 6)],
            ),
            indent=2,
        )
    )
